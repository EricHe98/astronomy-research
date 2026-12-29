"""Eclipse timings and a coplanar short-period perturbation model."""

from motion import T0, DEG, Y, mean, kepler, state, centers, linear
import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from scipy.signal import find_peaks
from scipy.stats import binned_statistic

H = 1.6278 / 2
REF = 2061.261


def etv(t, p):
    P, w, e, rate, tc = p[:5]
    M = (
        mean(np.pi / 2 - w * DEG, e)
        + (t - tc) * (2 * np.pi / P - rate * DEG / Y)
        + np.pi
    ) % (2 * np.pi) - np.pi
    E = kepler(M, e)
    f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    m = 1.44 / (1.44 + 0.984 + 0.944)
    dyn = (
        m
        * (2 * H) ** 2
        / (2 * np.pi * P)
        * (f - M + e * np.sin(f))
        / (1 - e * e) ** 1.5
    )
    return dyn - 0.1313 * 499.005 / 86400 * state(t, p)[1]


def profile(x, half=0.097):
    # Projected overlap of equal disks. Fit scale and continuum locally.
    r = np.minimum(1, np.hypot(np.sin(x * np.pi / H), 0.02) / np.sin(half * np.pi / H))
    return 2 / np.pi * (np.arccos(r) - r * np.sqrt(1 - r * r))


def one(tx, y, t, span=0.19, degree=2, half=0.097):
    use = abs(tx - t) < span
    x = tx[use] - t
    yy = y[use]
    if min((x < -0.1).sum(), (x > 0.1).sum(), (abs(x) < 0.065).sum()) < 10:
        return None
    base = np.vander(x, degree + 1)

    def res(u):
        a = np.c_[base, -profile(x - u, half)]
        w = np.linalg.lstsq(a, yy, rcond=None)[0]
        return a @ w - yy, w[-1]

    u = minimize_scalar(
        lambda u: np.sum(res(u)[0] ** 2),
        bounds=(-0.055, 0.055),
        method="bounded",
        options={"xatol": 1e-8},
    ).x
    r, depth = res(u)
    return u, depth, np.std(r), len(x)


def timings(d, ref=REF, span=0.19, degree=2, half=0.097):
    t, y = d.T
    k = np.arange(
        int(np.floor((t.min() - ref) / H)), int(np.ceil((t.max() - ref) / H)) + 1
    )
    a = []
    for n in k:
        c = ref + n * H
        lo, hi = np.searchsorted(t, [c - span, c + span])
        v = one(t[lo:hi], y[lo:hi], c, span, degree, half)
        a.append([n, c, *(v if v is not None else [np.nan] * 4)])
    return np.array(a)


def residuals(a, p, exclude, offset=0, parity=False):
    t = a[:, 1]
    m = np.isfinite(a[:, 2]) & ~exclude
    z = etv(t + offset, p)
    x = np.column_stack([np.ones(len(a)), t - t.mean()])
    if parity:
        x = np.c_[x, a[:, 0] % 2]
    diff = a[:, 2] - z
    r, b = linear(x[m], diff[m], np.ones(m.sum()))
    return m, diff - x @ b, z, b
