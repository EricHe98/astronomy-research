"""Two eclipse clocks, in seconds relative to Xu et al.'s tabulated linear ephemeris."""

import numpy as np
from geometry import EPOCH, delay, orbit
from scipy.optimize import least_squares, minimize_scalar

REF = 58124.03145
INNER = 0.380167
SEC = 86400.0


def published(t, z):
    d = (t - 53193.824274) / 365.25
    return delay(t, z) + z[:, 9, None] + z[:, 10, None] * d + z[:, 11, None] * d**2


def year(t):
    return np.floor((t - 53193 + 100) / 365.25)


def weights(t, err):
    season = year(t)
    w = np.hypot(SEC * err, 50.0) ** -2
    for s in set(season):
        mask = season == s
        w[mask] /= 1 + sum(w[mask]) * 45**2
    return w


def timing(tim, model="free"):
    t, oc, err = tim.T
    w = weights(t, err)

    def basis(t, z=None):
        u = (t - EPOCH) / 365.25
        B = np.c_[np.ones(len(u)), u, u * u]
        if z is not None:
            B = np.c_[B, np.array(orbit(t, np.array([*z[:2], 0.0, z[2]]))).T]
        return B

    def linear(z):
        A = basis(t, z)
        b = np.linalg.lstsq(A * np.sqrt(w[:, None]), oc * SEC * np.sqrt(w), rcond=None)[0]
        return b, (oc * SEC - A @ b) * np.sqrt(w)

    z = None
    if model == "free":
        candidates = [
            least_squares(
                lambda z: linear(z)[1], [p, 0.35, m], bounds=([1300, 0.01, -15], [3000, 0.9, 15])
            )
            for p in [1600, 1974, 2350]
            for m in (0, 3)
        ]
        z = min(candidates, key=lambda a: a.cost).x
    b, res = linear(z)
    return lambda t: basis(t, z) @ b, z, b, res @ res


def eclipses(d, dt, width=0.15, slope=False):
    # Fit each type of eclipse separately in 4-day blocks. Fold the integration midpoints.
    t = d[:, 0]
    k = np.round((t - REF) / INNER * 2)
    ph = (t - REF) / INNER - k / 2
    blocks = np.floor((t - t[0]) / 4)
    rows = []
    for j in np.unique(blocks):
        out = []
        for sec in [0, 1]:
            ix = (blocks == j) & (k % 2 == sec) & (abs(ph) < width)
            if ix.sum() < 22:
                break
            x = ph[ix]
            offsets = (np.arange(9) - 4) / 9 * dt / INNER
            for y in d[ix, 1:].T:
                y = y / np.median(y)

                def f(s):
                    v = (x[:, None] + offsets - s / (SEC * INNER)) / width
                    B = np.array(
                        [
                            np.mean(v**i, axis=1)
                            for i in ([0, 1, 2, 4, 6, 8] if slope else [0, 2, 4, 6, 8])
                        ]
                    ).T
                    res = y - B @ np.linalg.lstsq(B, y, rcond=None)[0]
                    return res @ res

                out.append(minimize_scalar(f, method="bounded", bounds=(-1600, 2500)).x)
        if len(out) == 4:
            rows.append([np.mean(t[blocks == j]), *out])
    return np.array(rows)


def epoch(b):
    a = np.array(b["blocks"][0])
    mid = np.median(a[:, 0])
    # TT-UTC is 69.184 s for these sectors. Heliocentric vs barycentric adds seconds.
    p, s = np.median(a[:, [1, 3]], axis=0) - 69
    checks = np.array([np.median(np.array(h)[:, [1, 3]], axis=0).mean() - 69 for h in b["blocks"]])
    pdc = np.median(a[:, [2, 4]], axis=0).mean() - 69
    m = (p + s) / 2
    sig = np.linalg.norm([5, 50, (p - s) / 2, max(abs(checks - m))])
    return np.r_[mid, p, s, m, sig, checks[1:], pdc]


def sky_clock(tim, q, scale=1.0):
    t, oc, err = tim.T
    w = weights(t, err)
    u = (t - EPOCH) / 365.25
    y = oc * SEC - scale * delay(t, q)
    p = np.polyfit(u, y, 2, w=np.sqrt(w))
    return lambda s: np.polyval(p, (s - EPOCH) / 365.25) + scale * delay(s, q), sum(
        w * (y - np.polyval(p, u)) ** 2
    )


def measure(d, z, q, history):
    e = np.array([epoch(b) for b in d.values()])
    u = e[:, 0]
    allpost = published(u, z)
    models = [np.median(allpost, axis=0), timing(history)[0](u), timing(history, "null")[0](u)]
    for s in (1.0, -1.0):
        models.append(sky_clock(history, q, s)[0](u))
    pred = np.array(models)
    r = pred[:, 3:] - e[None, 3:, 3]
    return e, pred, np.sqrt((r**2).mean(1)), np.sum((r / e[None, 3:, 4]) ** 2, axis=1)


def quadratic(t, tim):
    # Conservative uncertainty at least the seasonal deletion scatter,
    # even if the nominal quadratic covariance is small.
    T, y, err = tim.T
    w = weights(T, err)
    g = year(T)

    def design(t):
        return np.vander((t - EPOCH) / 365.25, 3)

    M = design(T)
    b = timing(tim, "null")
    res = b[0](t)
    leave = np.array([timing(tim[g != a], "null")[0](t) for a in np.unique(g)])
    sd = np.sqrt((len(leave) - 1) * leave.var(0))
    cov = np.linalg.inv(M.T @ (M * w[:, None])) * max(1.0, b[-1] / (len(np.unique(g)) - 3))
    return res, np.maximum(sd, np.sqrt(np.sum(design(t) @ cov * design(t), axis=1)))
