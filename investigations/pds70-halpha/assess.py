"""Compare PDS 70 to every other position at the same projected radii."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter

from native import Fit, empirical, locate

C = Path("../../data/cache")
GROUPS = ["early", "reference", "feb", "march"]
POLAR = np.array(
    [
        [[177, 143.4], [215, 276]],
        [[150, 130], [208, 268]],
        [[145, 126], [205, 266]],
        [[145, 126], [205, 266]],
    ]
)


def roster(groups):
    rows = []
    data = []
    for i, k in enumerate(groups):
        rows.extend(
            [dict(v, year=i) for v in json.loads((C / (k + ".json")).read_text())]
        )
        with np.load(C / (k + ".npz")) as f:
            data.append(dict(f))
    arrays = {k: np.concatenate([v[k] for v in data]) for k in data[0]}
    a = arrays["rate"]
    use = (a[:, 8:15, 8:15].sum((1, 2)) > 1500) & (a.max((1, 2)) > 150)
    print("measured", len(a), use.sum(), flush=True)
    return [v for v, ok in zip(rows, use, strict=True) if ok], {
        k: v[use] for k, v in arrays.items()
    }


def calibrate(rows, data, modes=8, ridge=30):
    years = np.array([r["year"] for r in rows])
    a, e, q, cd, xy = [data[k] for k in ("rate", "err", "dq", "cd", "xy")]
    t = np.array([r["t"] for r in rows])
    m = Fit(a, e, q, cd, xy, years, modes=modes, t=t, ridge=ridge)
    psf = empirical(a, q, xy, m.scale)
    m.psf = psf
    m.count = int(years.max() + 1)
    m.groups = rows
    return m


def coords(n, da=0):
    return np.array([[locate(r, p + da) for r, p in d] for d in POLAR[:n]])


def design(m, pos):
    return np.column_stack(
        [
            m.template(off, emp=m.psf) * (m.epoch == i)
            for i, planets in enumerate(pos)
            for off in planets
        ]
    )


def fit(m, pos):
    t = design(m, pos)
    f = m.residual(t)
    gram = t.T @ (m.w[:, None] * f)
    cov = np.linalg.inv(gram)
    v = cov @ (t.T @ m.yw)
    return v, cov, t, f


def rolls(m, v, cov, t, f):
    # Project the score back onto observations, cluster by visit or common roll.
    residual = m.res - f @ v
    score = f.T * (residual * m.w)
    values = []
    for field in ["visit", "angle", "season"]:
        if field == "season":
            key = [(r["year"], int((r["mjd"] + 0.5) // 1)) for r in m.groups]
        elif field == "angle":
            key = [(r["year"], round(r["angle"])) for r in m.groups]
        else:
            key = [(r["year"], r["visit"]) for r in m.groups]
        _, block = np.unique(key, axis=0, return_inverse=True)
        B = np.array([np.bincount(block[m.L], u) for u in score])
        vals = cov @ B
        values.append(np.sqrt((vals**2).sum(1) * len(B[0]) / (len(B[0]) - 1)))
    return np.array(values)


def scan(m):
    # Blind search before looking up the planets. The full circle sets the radial noise.
    radii = np.arange(120, 261, 10)
    angles = np.arange(0, 360, 4)
    offsets = np.array([[locate(r, p) for p in angles] for r in radii])
    out = []
    for k in range(m.count):
        loc = m.epoch == k
        x = m.x[loc]
        y = m.y[loc]
        a = m.inv[m.L[loc]]
        w = m.w[loc]
        b = m.yw[loc]
        res = []
        for v in offsets.reshape(-1, 2):
            dx = (a[:, 0, 0] * v[0] + a[:, 0, 1] * v[1]) - x
            dy = (a[:, 1, 0] * v[0] + a[:, 1, 1] * v[1]) - y
            p = np.exp(-0.5 * (dx**2 + dy**2) / 0.77**2)
            res.append((p @ b) / np.sqrt(p @ (w * p)))
        out.append(np.reshape(res, offsets.shape[:2]))
    return offsets, np.array(out)


def ranks(offsets, corr):
    z = corr - np.median(corr, axis=2, keepdims=True)
    z /= np.std(corr, axis=2, keepdims=True)
    for k, im in enumerate(z):
        idx = np.argwhere(maximum_filter(im, (7, 9), mode=("nearest", "wrap")) == im)
        order = np.argsort(-im[tuple(idx.T)])
        pts = offsets[tuple(idx[order].T)]
        print("blind", k, np.column_stack([pts, im[tuple(idx[order].T)]])[:5].round(2))
        for loc in coords(len(z))[k]:
            match = np.where(np.linalg.norm(pts - loc, axis=1) <= 40)[0]
            print(
                "rank",
                match + 1,
                "of",
                len(idx),
                "nearest",
                np.linalg.norm(pts - loc, axis=1).min().round(1),
            )


def probes(m):
    base = coords(m.count)
    out = []
    for ang in np.arange(0, 360, 10):
        pos = coords(m.count, ang)
        if ang == 0:
            v, cov, t, f = fit(m, pos)
            print(
                "flux",
                v.round(3),
                "formal",
                np.sqrt(cov.diagonal()).round(3),
                "cluster",
                rolls(m, v, cov, t, f).round(3),
                flush=True,
            )
        else:
            v = fit(m, pos)[0]
        dist = np.linalg.norm(pos[:, :, None, :] - base[:, None, :, :], axis=-1).min(
            axis=-1
        )
        out.append(np.column_stack([v, dist.ravel()]))
    comp = np.array(out)
    for j, raw in enumerate(comp.transpose(1, 0, 2)):
        ctrl = raw[raw[:, 1] > 80, 0]
        print(
            "at",
            j,
            "raw",
            round(raw[0, 0], 2),
            "median",
            round(np.median(ctrl), 2),
            "sd",
            round(np.std(ctrl, ddof=1), 2),
            "z",
            round((raw[0, 0] - np.median(ctrl)) / np.std(ctrl, ddof=1), 2),
            ">=",
            sum(ctrl >= raw[0, 0]),
            len(ctrl),
        )
    return comp


if __name__ == "__main__":
    groups = GROUPS[: int(sys.argv[1])]
    m = calibrate(*roster(groups))
    offsets, c = scan(m)
    ranks(offsets, c)
    t = probes(m)
    np.savez(C / ("trial" + sys.argv[1] + ".npz"), offsets=offsets, c=c, t=t)
