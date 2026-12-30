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


def clock(rows, points, geometry="chord", order=1, short=None, limb=KEPLER):
    data = []
    for i, (j, e, q, t, use, n) in enumerate(rows):
        if not use:
            continue
        x, y = points[points[:, 0] == i, 1:].T
        exp = LC
        if short is not None:
            v = short[short[:, 0] == i, 1:]
            if len(v):
                x, y = v.T
                exp = LC / 6
        mid, dur, sm, sd, depth, rms = one(x, y, exp, int(j), limb, geometry, order)
        data.append([j, e, q, t + mid / 24, dur, sm, sd, depth, rms])
    return np.array(data)


def free_shape(rows, points):
    """Independent common impact by planet, with every midtime, width and depth free."""
    from scipy.optimize import minimize_scalar

    parts = []
    params = []
    for j in (0, 1):
        subset = rows.copy()
        subset[subset[:, 0] != j, 4] = 0
        n = subset[subset[:, 4] > 0, 5]

        def residual(impact):
            data = clock(subset, points, float(impact))
            return np.sum((n - 5) * data[:, 8] ** 2)

        fit = minimize_scalar(
            residual, method="bounded", bounds=(0.0, 0.94), options={"xatol": 2.0e-5}
        )
        assert fit.success
        params.append(fit.x)
        parts.append(clock(subset, points, float(fit.x)))
    return np.array(params), np.vstack(parts)


def backgrounds(arr, rows):
    """Consecutive 18-hour pieces of flux from the same star, partitioned by quarter."""
    q, t, y, s, flag = arr.T
    ok = (flag == 0) & np.isfinite(y + t)
    for mid in rows[:, 3]:
        ok &= abs(t - mid) > 0.4
    parts = []
    for qr in range(1, 18):
        i = np.flatnonzero(ok & (q == qr))
        for block in np.split(
            i, 1 + np.flatnonzero(abs(np.diff(t[i]) * 24 - LC) > 0.0005)
        ):
            num = len(block) // 36
            if num:
                b = y[block[: 36 * num]].reshape(num, 36)
                parts.extend(
                    np.column_stack(
                        [
                            np.full(num, qr),
                            (b / np.median(b, axis=1)[:, None] - 1) * 1000,
                        ]
                    )
                )
    return np.array(parts)


def calibrate(rows, points, noise, n=64):
    """Refit 2 x 64 schedules. Do not use the fitted template to synthesize the dips."""
    from test_duration import occultation
    from verify import widths, index
    from model import K

    obs = clock(rows, points)
    o = np.load("orbits.npz")
    s, v = o["sky"], o["variants"]
    d = widths(s, v)[0][:, index(obs)]
    impact = s[0][:, index(obs), 2] / v[0, :, 1, None]
    ar = np.arange(n)
    rng = np.random.default_rng(9275)
    u = rng.uniform(0.26, 0.44, n)
    w = rng.uniform(0.20, 0.34, n)
    scale = rng.uniform(0.98, 1.02, n)
    alloc = np.empty((len(obs), n), int)
    for q in np.unique(obs[:, 2]):
        mask = obs[:, 2] == q
        idx = np.flatnonzero(noise[:, 0] == q)
        alloc[mask] = np.stack(
            [rng.choice(idx, mask.sum(), replace=False) for i in ar], axis=1
        )
    results = []
    for i, (planet, *_) in enumerate(obs):
        j = int(planet)
        t = (np.arange(36) - 17.5) * LC
        mid = rng.uniform(-LC / 2, LC / 2, n)
        z = noise[alloc[i], 1:]
        yy = []
        for b in (0, 1):
            k = K[j] * scale
            r = impact[b, i]
            dur = d[b, i] * np.sqrt(((1 + k) ** 2 - r * r) / ((1 + K[j]) ** 2 - r * r))
            y = z - occultation(t, LC, mid, k, np.full(n, r), u, w, np.ones(n), dur)
            yy.append([one(t, a, LC, j)[1:4:2] for a in y])
        results.append(yy)
    return np.array(results)
