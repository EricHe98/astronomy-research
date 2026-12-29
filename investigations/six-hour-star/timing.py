"""Arrival times in seconds. Positive means that the source is farther away."""

import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from astropy.timeseries import LombScargle

TAU = 2 * np.pi


def ls(x, y):
    return np.linalg.lstsq(x, y, rcond=None)[0]


def orbit(t, p, epoch, e, w, light):
    # Eccentric anomaly and projected time, with w for the emitting star
    m = TAU * ((t - epoch) / p % 1)
    E = m + 0.85 * e * np.sign(np.sin(m))
    for _ in range(8):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    w = np.deg2rad(w)
    return light * (
        (np.cos(E) - e) * np.sin(w) + np.sqrt(1 - e**2) * np.sin(E) * np.cos(w)
    )


def wave(t, f, h=1):
    a = TAU * f * t[:, None] * np.arange(1, h + 1)
    return np.column_stack([np.cos(a), np.sin(a)])


def strongest(t, y, lo, hi):
    freq, power = LombScargle(t, y).autopower(
        minimum_frequency=lo, maximum_frequency=hi, samples_per_peak=8, method="fast"
    )
    f = freq[np.argmax(power)]

    def cost(v):
        X = np.c_[np.ones(len(y)), wave(t, v)]
        return np.sum((y - X @ ls(X, y)) ** 2)

    b = 0.25 / np.ptp(t)
    return minimize_scalar(
        cost, method="bounded", bounds=(f - b, f + b), options={"xatol": 1e-10}
    ).x


def segments(t, y, f, span=2):
    g = np.floor((t - t.min()) / span)
    out = []
    for i in np.unique(g):
        k = g == i
        if k.sum() < 60 or np.ptp(t[k]) < span * 0.48:
            continue
        dt = t[k] - np.mean(t[k])
        X = np.c_[np.ones(len(dt)), dt, wave(t[k], f)]
        a, b = ls(X, y[k])[-2:]
        out.append([t[k].mean(), a, b])
    d, a, b = np.array(out).T
    w = a + 1j * b
    return np.c_[d, np.angle(w / np.mean(w)) * 86400 / (TAU * f), abs(w)]


def delaysearch(d):
    t, y = d[:, :2].T
    base = np.c_[np.ones(len(t)), t - t.mean()]
    y = y - base @ ls(base, y)
    grid = np.linspace(1 / 160, 1 / 20, 400)
    null = np.linalg.qr(base)[0]
    W = np.array([wave(t, w) for w in grid])
    Q = np.linalg.qr(W - null @ (null.T @ W))[0]

    def scan(h):
        return np.sum(
            (h @ Q.transpose(1, 0, 2).reshape(len(t), -1)).reshape(-1, len(grid), 2)
            ** 2,
            axis=-1,
        ) / np.sum(h**2, axis=-1, keepdims=True)

    fit = scan(y)[0]
    p = 1 / grid[np.argmax(fit)]
    rng = np.random.default_rng(5980)
    # Blocks of three time measurements, roll first so the edge moves.
    blocks = np.arange(len(t) // 3 * 3).reshape(-1, 3)
    Y = []
    for _ in range(2048):
        j = np.r_[rng.permutation(blocks).ravel(), np.arange(blocks.size, len(t))]
        y0 = np.roll(y, rng.integers(len(t)))[j]
        Y.append(y0 - base @ ls(base, y0))
    m = scan(np.array(Y)).max(axis=1)

    def pred(z):
        P, dt, e, w, a = z
        v = orbit(t, P, t[0] + dt * P, e, w, a)
        return v - base @ ls(base, v)

    best = None
    for dt in np.arange(0, 1, 0.125):
        for w in [0, 180]:
            r = least_squares(
                lambda z: pred(z) - y,
                [p, dt, 0.25, w, 1.4 * y.std()],
                bounds=([20, -2, 0, -720, 0], [160, 3, 0.95, 720, 5000]),
            )
            if best is None or r.cost < best.cost:
                best = r
    return p, fit.max(), int((m >= fit.max()).sum()), best.x, np.std(best.fun)


def synthetic(t):
    # The time gaps are real. The generator shares the orbit convention.
    f = 1 / 0.252527
    z = orbit(t, 96.56, 1183.4 - 7000, 0.815, 252, 208)
    rng = np.random.default_rng(38)
    phase = TAU * f * t
    noise = rng.normal(0, 2, len(t))
    out = []
    for s in [-3, 0, 1]:
        a = phase - TAU * f * z * s / 86400
        d = segments(t, 4 * np.sin(a) + 0.9 * np.sin(2 * a + 0.62) + noise, f)
        X = np.c_[
            np.ones(len(d)),
            d[:, 0] - d[:, 0].mean(),
            orbit(d[:, 0], 96.56, -5816.6, 0.815, 252, 208),
        ]
        out.append(ls(X, d[:, 1])[-1])
    return np.array(out)


def blind(x):
    from astropy.timeseries import BoxLeastSquares
    from scipy.ndimage import median_filter
    from scipy.signal import find_peaks

    t, s, y = x[:, :3].T
    u = y.copy()
    v = y.copy()
    w = np.zeros_like(t)
    for sec in np.unique(s):
        k = s == sec
        u[k] = y[k] / np.median(y[k]) - 1
        dt = np.median(np.diff(t[k]))
        v[k] = u[k] - median_filter(u[k], int(0.72 / dt) // 2 * 2 + 1)
        w[k] = dt**-0.5
    r = BoxLeastSquares(t, u, w).power(np.linspace(10, 30, 18001), 0.9, oversample=5)
    box = r.period[r.power.argmax()]
    k = abs(v) < 0.022
    f, q = LombScargle(t[k], v[k], w[k]).autopower(
        minimum_frequency=2, maximum_frequency=8, samples_per_peak=10
    )
    i = find_peaks(q)[0]
    j = i[np.argsort(-q[i])[:8]]
    return box, 1 / f[j]
