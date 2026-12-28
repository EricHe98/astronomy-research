"""Time two edges without assuming a period derivative or transit-depth evolution."""

import csv
from pathlib import Path

import numpy as np

# BTJD, days, nominal half separation in minutes, step half-length in minutes
ELEMENTS = {
    "K": (1162.09128, 1.48111916, 107.5, 19.0),
    "H": (-2045.641428, 2.2047354, 108.0, 20.0),
    "T": (3183.566347, 1.90261227, 49.0, 28.0),
}
ELEMENTS["F"] = ELEMENTS["K"]


def load(step=None):
    base = Path("../../data/cache/k9") if step else Path(".")
    with (
        base / ("manifest-" + step + ".csv" if step else "manifest.csv")
    ).open() as fp:
        rows = list(csv.DictReader(fp))
    result = {}
    with np.load(base / ((step or "series") + ".npz")) as a:
        for row in rows:
            key = row["star"], int(row["sector"])
            dt, y, p = a["".join(map(str, key))]
            assert len(dt) == int(row["good"]) and dt[0] == 0 and np.min(dt[1:]) > 0
            t = float(row["start_btjd"]) + np.cumsum(dt) / 86400000
            result[key] = (
                t,
                y * 0.1,
                p * 0.1,
                float(row["tstart"]),
                float(row["tstop"]),
            )
    return result


def events(key, data, offset=0):
    a, _s = key
    t, y, p, lo, hi = data
    t0, per, h, _d = ELEMENTS[a]
    # Include both edges even for a partial event at a sector boundary.
    for i in range(
        int(np.ceil((lo - t0) / per - offset - (h + 55) / 1440 / per)),
        int(np.floor((hi - t0) / per - offset + (h + 55) / 1440 / per)) + 1,
    ):
        mid = t0 + per * (i + offset)
        j, k = t.searchsorted([mid - 0.205, mid + 0.205])
        yield i, mid, (t[j:k] - mid) * 1440, y[j:k], p[j:k]


def step(x, mid, tau, sampling):
    u = np.clip((x[:, None] + sampling - mid) / tau, -1.0, 1.0)
    v = np.sqrt(1 - u * u)
    return (
        (np.arccos(u) - u * v).mean(1) / np.pi,
        2 * v.mean(1) / (tau * np.pi),
        2 * (v * u).mean(1) / (tau * np.pi),
    )


def edge(x, y, d, exp, tilt=True, fixed=False):
    # Mask and order determined by timestamps only. x increases towards the exterior.
    sample = exp * np.array([-0.4, -0.2, 0, 0.2, 0.4])
    m, tau = 0.0, d
    w = np.ones(len(x))
    X = x / 50
    for it in range(20):
        a, b, c = step(x, m, tau, sample)
        design = [np.ones_like(x), X, a]
        if tilt:
            design.append(a * X)
        design = np.column_stack(design)
        coef = np.linalg.lstsq(design * w[:, None], y * w, rcond=None)[0]
        resid = y - design @ coef
        gap = coef[2] + (coef[3] * X if tilt else 0)
        cols = [design, b * gap]
        if not fixed:
            cols.append(c * gap)
        corr = np.linalg.lstsq(
            np.column_stack(cols) * w[:, None], resid * w, rcond=None
        )[0][len(coef) :]
        newm = np.clip(m + np.clip(corr[0], -5, 5), -19, 19)
        newtau = (
            d if fixed else np.clip(tau + np.clip(corr[1], -4, 4), 0.55 * d, 1.5 * d)
        )
        w = (1 + (resid / 600) ** 2) ** (-0.25)
        if it >= 4 and abs(newm - m) + abs(newtau - tau) < 0.0001:
            break
        m, tau = newm, newtau
    return m, tau, -coef[2], np.std(resid)


def measure(a, t, y, window=50.0, tilt=True, fixed=False, half=None):
    _, _, h, d = ELEMENTS[a]
    if half is not None:
        d = half
    w = min(window, h - 2)
    exp = 1 / 3 if a == "F" else 2.0
    pairs = []
    for side in (-1, 1):
        x = side * t - h
        keep = np.abs(x) < w
        v = x[keep]
        if (
            len(v) < 1.5 * w / exp
            or (v < -24).sum() < 10 / exp
            or (v > 24).sum() < 10 / exp
            or (abs(v) < 18).sum() < 27 / exp
        ):
            return None
        pairs.append((v, y[keep]))
    l, u = [edge(x, v, d, exp, tilt, fixed) for x, v in pairs]
    return np.array([2 * h + l[0] + u[0], (u[0] - l[0]) / 2, *l, *u])


def run(data, **kwargs):
    out = {}
    for key, stream in data.items():
        a, s = key
        for i, mid, t, y, p in events(key, stream):
            m = measure(a, t, y, **kwargs)
            if m is None:
                continue
            out[a, s, i] = np.array([mid, *m, *measure(a, t, p, **kwargs)])
    return out
