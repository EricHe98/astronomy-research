"""A rotating eccentric outer orbit. Epochs BJD(TDB)−2454833."""

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from scipy.ndimage import median_filter
from scipy.stats import binned_statistic

T0 = 2090.068
DEG = np.pi / 180
Y = 365.25
# Alonso et al. (2015), Table 1. FIES, HARPS-N, ISIS.
A15 = np.array(
    [
        [7150.63672, 39.1, 0.4],
        [7164.62688, -74.2, 0.2],
        [7165.55411, -75.7, 0.2],
        [7166.56063, -73, 0.2],
        [7167.55627, -68.5, 0.2],
        [7183.56465, 32.7, 3.4],
    ]
)
A15[:, 0] -= 4833


def kepler(M, e):
    E = M + e * np.sin(M)
    for _ in range(5):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def mean(f, e):
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
    return E - e * np.sin(E)


def state(t, p, speed=False):
    P, w0, e, rate, t0 = p[:5]
    dt = t - t0
    w = w0 * DEG + dt * rate * DEG / Y
    M = mean(np.pi / 2 - w0 * DEG, e) + dt * (2 * np.pi / P - rate * DEG / Y)
    E = kepler(M, e)
    x = np.cos(E) - e
    y = np.sqrt(1 - e * e) * np.sin(E)
    u = x * np.cos(w) - y * np.sin(w)
    z = x * np.sin(w) + y * np.cos(w)
    if speed:
        # An analytic transverse speed avoids taking differences twice when
        # fitting a speed and its parameter derivatives at the same time.
        g = rate * DEG / Y
        sin_longitude = z / (1 - e * np.cos(E))
        du = (
            -(2 * np.pi / P - g) * (sin_longitude + e * np.sin(w)) / np.sqrt(1 - e**2)
            - g * z
        )
        return u, z, du
    return u, z, u / (1 - e * np.cos(E)) + e * np.cos(w)


def velocity(t, p):
    return p[5] * state(t, p)[2] + p[6]


def photosphere(t, p):
    u, z, v = state(t, p)
    return u, z * np.cos(89.28 * DEG)


def linear(x, y, s):
    a = np.linalg.lstsq(x / s[:, None], y / s, rcond=None)[0]
    return (x @ a - y) / s, a


def scans(d, p=None, floor=0.1, free=False):
    t, ang, px, y, e = d[:, :5].T
    c = np.cos(ang)
    s = np.sin(ang)
    t1 = (t - 3000) / Y
    x = np.c_[c, s, t1 * c, t1 * s, px]
    if p is not None:
        u, v = photosphere(t, p)
        if free:
            x = np.c_[x, c * u, s * u, c * v, s * v]
        else:
            x = np.c_[x, c * u + s * v, s * u - c * v]
    return linear(x, y, np.hypot(e, floor))


def search(d, N=256):
    t, y, err = d[:, :3].T
    # Group repeated visits on the same day so each night is exchanged as a unit.
    i = np.r_[0, (np.diff(t) > 1).cumsum()]
    t = np.bincount(i, t) / np.bincount(i)
    y = np.bincount(i, y) / np.bincount(i)
    f = np.arange(1 / 100, 1 / 3, 1 / (10 * np.ptp(t)))
    th = 2 * np.pi * f[:, None] * (t - t.mean())
    x = np.stack([np.cos(th), np.sin(th)], axis=-1)
    x -= x.mean(axis=1, keepdims=True)
    q = np.linalg.qr(x)[0]
    rng = np.random.default_rng(144548)
    draws = np.stack([y] + [rng.permutation(y) for _ in range(N)])
    draws -= draws.mean(axis=1, keepdims=True)
    draws /= np.linalg.norm(draws, axis=1)[:, None]
    r = (
        (
            draws @ q.reshape(len(f), -1, 2).transpose(1, 0, 2).reshape(len(t), -1)
        ).reshape(len(draws), -1, 2)
        ** 2
    ).sum(axis=-1)
    top = find_peaks(r[0], distance=8)[0]
    best = top[np.argsort(r[0, top])[::-1][:5]]
    return np.c_[1 / f[best], r[0, best]], (r[1:].max(1) >= r[0].max()).sum()


def inner_period(d):
    # Autocorrelation of changes on 2-hour scales, winsorized against deep outer eclipses.
    t, y = d.T
    bins = np.arange(t[0] - 0.001, t[-1] + 0.002, 0.002)
    a = binned_statistic(t, y, "median", bins)[0]
    ok = np.isfinite(a)
    grid = np.arange(len(a))
    b = np.interp(grid, grid[ok], a[ok])
    c = np.clip(median_filter(b, 201) - b, 0, 0.022) * ok
    from scipy.signal import correlate

    r = correlate(c, c, mode="full")[len(c) - 1 :]
    l = np.arange(250, 2501)
    k = find_peaks(r[l])[0] + 250
    return k[np.argsort(r[k])[::-1][:6]] * 0.002


def event_pred(p, tm):
    dt = np.array(tm, float)
    for _ in range(5):
        u, _, v = state(dt, p, speed=True)
        dt -= u / v
    return dt, v


def fit(
    rv,
    sky,
    rate=None,
    k2=True,
    v0=3,
    ast=0.08,
    old=True,
    fixed=False,
    P=33.86,
    cov=False,
    data15=A15,
    late=None,
    events=None,
    free=False,
    initial=None,
):
    # parameter order P_sid, w, e, angular rate, lower conjunction, K, gamma, gamma_2015.
    p = np.array([P, 127.63, 0.2652, 8.58, T0, 58.52, -6.97, -6.97])
    if initial is not None:
        p = initial.copy()
    if rate is not None:
        p[3] = rate
    mask = np.ones(len(p), bool)
    if rate is not None:
        mask[3] = False
    if not old:
        mask[7] = False
    if rv is None:
        mask[5:] = False
    if fixed:
        mask[[1, 2, 4]] = False

    def fun(x):
        p[mask] = x
        rows = []
        if rv is not None:
            rows.append((velocity(rv[:, 0], p) - rv[:, 1]) / np.hypot(rv[:, 2], v0))
            if old:
                rows.append(
                    (velocity(data15[:, 0], p) + p[7] - p[6] - data15[:, 1])
                    / np.hypot(data15[:, 2], 1.8)
                )
        if sky is not None:
            rows.append(scans(sky, p, ast, free)[0])
        if k2 and not fixed:
            rows.append((p[[1, 2, 4]] - [127.63, 0.2652, T0]) / [0.6, 0.002, 0.008])
        if late is not None:
            # A measured conjunction and local speed. Unwrap the same conjunction.
            tm, vm, st, sv = late
            dt, vp = event_pred(p, tm)
            rows.append(np.array([(dt - tm) / st, (vp - vm) / sv]))
        if events is not None:
            tm, vm, st, sv = events.T
            dt, v = event_pred(p, tm)
            rows.extend([(dt - tm) / st, (v - vm) / sv])
        return np.hstack(rows)

    sol = least_squares(fun, p[mask], x_scale="jac", ftol=1e-11, xtol=1e-12)
    assert sol.success
    p[mask] = sol.x
    er = np.zeros_like(p)
    er[mask] = np.linalg.pinv(sol.jac.T @ sol.jac).diagonal() ** 0.5
    if cov:
        return 2 * sol.cost, p.copy(), np.linalg.inv(sol.jac.T @ sol.jac)
    return 2 * sol.cost, p.copy(), er


from scipy.optimize import brentq


def centers(p, lo=5950, hi=5979):
    t = np.arange(lo - 1, hi + 1, 0.1)
    u = state(t, p)[0]
    roots = [
        brentq(lambda t: state(t, p)[0], a, a + 0.1) for a in t[:-1][u[1:] * u[:-1] < 0]
    ]
    return np.array([[t, *state(t, p, speed=True)[1:]] for t in roots if lo < t < hi])
