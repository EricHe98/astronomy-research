"""Timing in seconds against integer-cycle linear ephemerides. Times are BTJD."""

import numpy as np
from scipy.optimize import least_squares

DAY = 86400
EPH = {
    "DE": (-4215.445957, 0.3641393156),
    "RR": (-5476.9515, 0.303703648),
    "AA": (-13803.65075, 0.2615397362),
    "GK": (-14456.16237, 0.3443308426),
}


def normalize(a, medians):
    out = np.asarray(a, float).copy()
    for j, med in zip([1, 3], medians):
        out[j : j + 2] /= med
    return out


def clean(a, pdc=False):
    t, y, e, b, s, q = a
    if pdc:
        y, e = b, s
    ok = np.isfinite(t + y + e) & (e > 0) & (q == 0)
    return t[ok], y[ok], e[ok]


def blind(a):
    from astropy.timeseries import BoxLeastSquares
    from scipy.ndimage import median_filter

    t, y, e = clean(a)
    y = (y - median_filter(y, size=85)) / np.median(e)
    z = BoxLeastSquares(t, np.clip(y, -150, 8))
    f = np.arange(1 / 0.48, 1 / 0.18, 0.00085)
    b = z.power(1 / f, [0.006, 0.012, 0.018, 0.024], oversample=8)
    j = b.power.argmax()
    return b.period[j], b.transit_time[j], b.depth_snr[j]


def windows(a, ep, pdc=False, radius=3200, degree=2, inner=1400):
    t, y, e = clean(a, pdc)
    t0, p = ep
    n = np.rint((t - t0) / p)
    x = (t - t0 - n * p) * DAY
    med = 1.0  # Fluxes and errors already divided by full-sector medians.
    good = abs(x) <= radius
    x, n, y, e = [v[good] for v in (x, n, y, e)]
    out = []
    for k in np.unique(n):
        i = n == k
        u = x[i]
        z = y[i]
        w = e[i]
        b = abs(u) > inner
        if (
            min(sum(u < -inner), sum(u > inner)) < 4
            or min(sum((u < 0) & ~b), sum((u > 0) & ~b)) < 4
        ):
            continue
        for _ in range(3):
            if b.sum() < 10:
                break
            model = np.polyval(
                np.polyfit(u[b] / radius, z[b], degree, w=1 / w[b]), u / radius
            )
            b &= abs(z - model) < 5 * w
        if b.sum() < 10 or np.median(model) < 0.5 * med:
            continue
        out.append(np.array([u, n[i], (model - z) / med, w / med]))
    return np.hstack(out)


def ramp(x, d):
    # primitive of a linear contact of length d and midpoint zero
    a = np.clip(x + d / 2, 0, d)
    return a * a / (2 * d) + np.maximum(x - d / 2, 0)


def profile(x, dt, width, ing):
    u = width / 2 - np.abs(x)
    return (ramp(u + dt / 2, ing) - ramp(u - dt / 2, ing)) / dt


def shape_fit(v, dt, start=None, limit=350):
    x, n, y, e = v
    if start is None:
        centers = np.arange(-1350, 1351, 60)
        z = np.array([np.median(y[abs(x - k) < 70]) for k in centers])
        depth = max(0.003, np.nanpercentile(z, 90))
        core = centers[z > depth * 0.5]
        m = np.median(core) if len(core) else 0.0
        start = [
            np.clip(m, -limit * 0.9, limit * 0.9),
            np.clip(60 * len(core), 400, 2150),
            140,
            np.clip(depth, 0.003, 1.1),
        ]

    def fun(p):
        center, w, d, f = p
        return (y - f * profile(x - center, dt, w, d)) / e

    res = least_squares(
        fun,
        start,
        bounds=([-limit, 260, 5, 0], [limit, 2400, 850, 1.5]),
        x_scale="jac",
        loss="soft_l1",
        f_scale=2,
    )
    assert res.success
    return res.x, np.sqrt(np.diag(np.linalg.pinv(res.jac.T @ res.jac))), res.cost


def fixed(v, dt, shape, seed, side=0, scale=2):
    x, n, y, e = v
    ok = abs(x - seed) < 1400
    if side:
        ok &= (x - seed) * side > 0
    x, y, e = x[ok], y[ok], e[ok]

    def fun(p):
        return (y - p[1] * profile(x - p[0], dt, *shape)) / e

    res = least_squares(
        fun,
        [seed, max(0.005, np.median(y[abs(x - seed) < shape[0] * 0.375]))],
        loss="soft_l1",
        f_scale=scale,
        x_scale="jac",
        bounds=([seed - 200, 0], [seed + 200, 1.5]),
    )
    assert res.success
    return *res.x, np.sqrt(np.linalg.inv(res.jac.T @ res.jac)[0, 0])


def start(name):
    epoch, p = EPH[name[:2]]
    shift = -285 if name.startswith("DE") else 0
    return (epoch + shift / DAY, p), shift


def reference(data, train):
    results = {}
    for name in train:
        if name.endswith("f"):
            continue
        v = windows(data[name], start(name)[0])
        results[name] = shape_fit(v, 120)[0]
    return {
        s: np.median([x[1:3] for k, x in results.items() if k.startswith(s)], axis=0)
        for s in ("DE", "RR")
    }


def measure(a, name, shape):
    ep, offset = start(name)
    dt = 20 if name.endswith("f") else (200 if name.endswith("q") else 120)
    v = windows(a, ep)
    seed = shape_fit(v, dt)[0]
    t, depth, formal = fixed(v, dt, shape, seed[0])
    edges = np.array([fixed(v, dt, shape, t, j)[0] for j in (-1, 1)])
    epochs = np.unique(v[1])
    red = [seed[0], fixed(v, dt, shape, t, scale=0.9)[0]]
    for options in [
        dict(degree=1),
        dict(radius=2600),
        dict(radius=3860),
        dict(pdc=True),
    ]:
        red.append(fixed(windows(a, ep, **options), dt, shape, t)[0])

    # Consecutive blocks in time. Half-sector split also uses actual largest gap.
    def jack(groups):
        labels = np.unique(groups)
        est = np.array([fixed(v[:, groups != j], dt, shape, t)[0] for j in labels])
        return np.sqrt((len(est) - 1) * np.var(est))

    blocks = jack(np.floor((v[1] - min(epochs)) * ep[1] / 4))
    mid = (
        epochs[np.argmax(np.diff(epochs))]
        if max(np.diff(epochs)) > 1
        else np.median(epochs)
    )
    if min(np.mean(epochs <= mid), np.mean(epochs > mid)) < 0.25:
        mid = np.median(epochs)
    half = jack(v[1] > mid)
    floor = (
        np.interp(1 / depth, [10, 25, 100], [1, 2, 6])
        if depth >= 0.01
        else 0.06 / depth
    )
    errors = np.array(
        [formal, floor, blocks, half, max(abs(np.array(red) - t)), max(abs(edges - t))]
    )
    # Effective cycle from exposures sampling the slopes, independent of their residuals.
    slopes = (
        profile(v[0] - t + 1, dt, *shape) - profile(v[0] - t - 1, dt, *shape)
    ) / v[3]
    cycle = np.average(v[1], weights=slopes**2)
    return dict(
        epoch=cycle,
        time=t + offset,
        err=max(errors),
        depth=depth,
        edges=edges + offset,
        variants=np.array(red) + offset,
        errors=errors,
        n=len(epochs),
        width=seed[1],
        ing=seed[2],
    )


def batch(data, keys, shapes):
    out = {}
    for k in keys:
        r = out[k] = measure(data[k], k, shapes[k[:2]])
        print(
            k,
            r["n"],
            round(r["epoch"], 2),
            round(r["time"], 2),
            round(r["err"], 2),
            "edges",
            np.round(r["edges"], 2),
            "errors",
            np.round(r["errors"], 2),
        )
    return out
