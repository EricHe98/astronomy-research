import numpy as np
from scipy.ndimage import median_filter
from pathlib import Path


def deep(arr):
    good = np.isfinite(arr[:, 2]) & (arr[:, 4] == 0)
    q, t, y = arr[good, :3].T
    med = median_filter(y, size=49, mode="nearest")
    z = 1 - y / med
    idx = np.where(z > 0.00245)[0]
    groups = np.split(idx, 1 + np.flatnonzero(np.diff(t[idx]) > 0.09))
    return np.array(
        [
            ((t[i] * z[i]).sum() / z[i].sum(), len(i), z[i].max(), q[i[0]])
            for i in groups
            if len(i) >= 3
        ]
    )


from model import one, K, BASE, KEPLER, PAPER

LC = 29.4244 / 60


def benchmark(arr):
    d = deep(arr)
    t = d[:, 0]
    dt = abs(t[:, None] - t)
    b = np.logical_or.reduce([np.abs(dt / j - 19.24) < 0.058 for j in range(1, 4)]).any(
        1
    )
    q, t, y, s, flag = arr.T
    rows = []
    for j, mask in enumerate((b, ~b)):
        ts = d[mask, 0]
        cycles = np.diff(ts) / [19.24, 38.94][j]
        assert abs(cycles - cycles.round()).max() < 0.015
        epochs = np.r_[1, 1 + np.cumsum(cycles.round())].astype(int)
        # Check phase origins after blind detection.
        assert abs(ts[0] - PAPER[(PAPER[:, 0] == j) & (PAPER[:, 1] == 1), 2][0]) < 0.04
        for e, center in zip(epochs, ts):
            x = (t - center) * 24
            m = (abs(x) < 9) & (flag == 0) & np.isfinite(y)
            for other in d[~mask, 0]:
                if abs(center - other) < 0.6:
                    m &= abs(t - other) * 24 > 3.0
            dur = BASE[j, 1]
            use = all(
                (
                    (abs(x[m] - side * dur / 2) < 1).sum() >= 2
                    and (side * x[m] > 3.5).sum() >= 3
                )
                for side in (-1, 1)
            )
            rows.append([j, e, q[np.nanargmin(abs(x))], center, use, m.sum()])
    return np.array(rows, float)


def cut(arr, rows):
    q, t, y, s, flag = arr.T
    out = []
    for i, (j, e, quarter, center, use, n) in enumerate(rows):
        x = (t - center) * 24
        m = (abs(x) < 9) & (flag == 0) & np.isfinite(y)
        for other in rows[rows[:, 0] != j, 3]:
            if abs(center - other) < 0.6:
                m &= abs(t - other) * 24 > 3.0
        assert m.sum() == n
        out.extend(zip(np.full(m.sum(), i), x[m], (y[m] / np.median(y[m]) - 1) * 1000))
    return np.array(out)


def clock(rows, points, geometry="chord", order=1):
    data = []
    for i, (j, e, q, t, use, n) in enumerate(rows):
        if not use:
            continue
        x, y = points[points[:, 0] == i, 1:].T
        mid, dur, sm, sd, depth, rms = one(x, y, LC, int(j), KEPLER, geometry, order)
        data.append([j, e, q, t + mid / 24, dur, sm, sd, depth, rms])
    return np.array(data)
