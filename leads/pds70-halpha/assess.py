"""Compare PDS 70 to every other position at the same projected radii."""

import csv

import numpy as np

from native import Fit, empirical, locate

GROUPS = ["early", "reference", "feb", "march"]
POLAR = np.array(
    [
        [[177, 143.4], [215, 276]],
        [[150, 130], [208, 268]],
        [[145, 126], [205, 266]],
        [[145, 126], [205, 266]],
    ]
)


def quality(a):
    return (a[:, 8:15, 8:15].sum((1, 2)) > 1500) & (a.max((1, 2)) > 150)


def inputs():
    with open("ledger.csv", encoding="utf8", newline="") as h:
        rows = list(csv.DictReader(h))
    with np.load("stamps.npz") as f:
        data = dict(f)
    use = quality(data["rate"])
    assert len(rows) == 666 and len({r["file"] for r in rows}) == 666
    for r, ok in zip(rows, use, strict=True):
        for key in ["mjd", "t", "angle", "rate", "x", "y", "sat"]:
            r[key] = float(r[key])
        assert int(r["used"]) == ok and r["sat"] == 0
        assert r["file"].startswith(r["visit"][:6]) and len(r["sha"]) == 64
    assert all(len(v) == 666 for v in data.values())
    xy = np.array([[r["x"], r["y"]] for r in rows])
    assert np.allclose(xy - np.rint(xy), data["xy"], atol=1e-9)
    return rows, data, use


def roster(inputs, groups):
    rows, data, use = inputs
    take = use & np.array([r["group"] in groups for r in rows])
    return [
        dict(r, year=groups.index(r["group"]))
        for r, ok in zip(rows, take, strict=True)
        if ok
    ], {k: v[take] for k, v in data.items()}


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


def byroll(m, slot):
    # Keep all data for the common PSF, estimate two independent flux parameters per angle.
    ang = np.array([round(r["angle"]) for r in m.groups])
    native = ang[m.L]
    keys = np.unique(ang[m.which == slot])
    x = design(m, coords(m.count))
    blocks = [x[:, j] for j in range(x.shape[1]) if j // 2 != slot]
    for k in keys:
        blocks.extend([(native == k) * x[:, j] for j in [2 * slot, 2 * slot + 1]])
    X = np.column_stack(blocks)
    F = m.residual(X)
    cov = np.linalg.inv(X.T @ (m.w[:, None] * F))
    v = cov @ (X.T @ m.yw)
    return np.c_[
        keys,
        np.array([sum((ang == k) & (m.which == slot)) for k in keys]),
        v[-2 * len(keys) :].reshape(-1, 2),
        np.sqrt(np.diag(cov))[-2 * len(keys) :].reshape(-1, 2),
    ]


def budget(m, q):
    v, cov, t, f = fit(m, coords(m.count))
    cluster = rolls(m, v, cov, t, f)
    s = np.array([np.std(x[x[:, 1] > 80, 0], ddof=1) for x in q.transpose(1, 0, 2)])
    noise = np.max(np.vstack([np.sqrt(np.diag(cov)), cluster, s]), axis=0)
    total = np.sqrt(noise**2 + (0.10**2 + 0.15**2) * v**2)
    return np.vstack([v, total, np.sqrt(np.diag(cov)), cluster, s])
