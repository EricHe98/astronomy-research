"""Geometry check independent of the empirical timing shape."""

from functools import lru_cache

import numpy as np
from eclipses import DAY, P, T, mad
from scipy.optimize import least_squares


@lru_cache(None)
def overlap(k):
    # Integrate radially in rings of the eclipsed star. Each radius contributes
    # the fraction of azimuth hidden by the foreground disk (radius ratio k).
    z = np.linspace(0, 1 + k, 2201)
    rr, w = np.polynomial.legendre.leggauss(64)
    lo = np.clip(abs(z - k), 0, 1)
    upper = np.minimum(z + k, 1)
    r = lo[:, None] + (upper - lo)[:, None] * (1 + rr) / 2
    a = (r**2 + z[:, None] ** 2 - k * k) / (2 * r * np.maximum(1.0e-12, z[:, None]))
    area = np.arccos(np.clip(a, -1, 1)) / np.pi * r * w * (upper - lo)[:, None]
    full = np.clip(k - z, 0, 1) ** 2
    # Blocked area and integral of mu, divided by pi R^2
    return (
        z,
        area.sum(1) + full,
        (area * np.sqrt(1 - r * r)).sum(1) + 2 / 3 * (1 - (1 - full) ** 1.5),
    )


def loss(t, j, inc, cad, u=0.35, scale=1.0, es=0.00674, legacy=False):
    # r1 and f describe the eclipsed star. At primary, the smaller disk is in front.
    r1, r2, f = (2.68, 2.53, 0.493) if (j % 2 == 0) != legacy else (2.53, 2.68, 0.448)
    sign = (-1) ** int(j)
    ro = 17.79 * (1 - 0.008**2) / (1 + sign * es)
    phase = (
        (2 * np.pi / P)
        * (t[:, None] + cad * np.arange(-4, 5) / 9)
        * (1 + sign * es) ** 2
        / (1 - 0.008**2) ** 1.5
    )
    # Locally circular arcs at the two conjunction speeds.
    z = (
        ro
        / (r1 * scale)
        * np.sqrt(np.sin(phase) ** 2 + np.cos(np.deg2rad(inc)) ** 2 * np.cos(phase) ** 2)
    )
    grid, A, B = overlap(r2 / r1)
    return f * np.interp(z, grid, ((1 - u) * A + u * B) / (1 - u / 3), right=0.0).mean(1)


def incl(a, e, u=0.35, scale=1.0, dilute=0.94, col=1, es=0.00674):
    s, j, tref, oc = e[:4]
    m = (a[7] == 0) & (np.abs(a[0] - tref) < 0.4) & np.isfinite(a[col])
    t = a[0, m] - tref - oc / DAY
    y = a[col, m] / np.median(a[col, m])
    cad = round(np.nanmedian(np.diff(a[0])) * 86400) / 86400
    init = {39: 76.6, 66: 79.0, 91: 82, 92: 82, 93: 82}[s]

    # Refit the center and continuum, keeping the assumed dilution explicit.
    def fun(p):
        i, c, z, b, d = p
        return (
            y - (z + b * t + d * t**2) * (1 - dilute * loss(t - c, j, i, cad, u, scale, es))
        ) * 1000

    r = least_squares(
        fun,
        [init, 0, 1, 0, 0],
        bounds=([73.5, -0.02, 0.8, -0.5, -1.5], [89.99, 0.02, 1.2, 0.5, 1.5]),
        loss="soft_l1",
        f_scale=2.0,
        max_nfev=80,
    )
    if not r.success:
        raise ValueError((j, r.message))
    return np.array([r.x[0], r.x[1] * DAY, mad(r.fun)])


def early(a):
    # A stacked onset diagnostic for S13, including unmatched secondary windows.
    cad = 30 / DAY
    samples = []
    for j in range(-375, -359):
        dt = a[0] - T - j * P / 2
        m = (abs(dt) < 0.37) & (a[7] == 0) & np.isfinite(a[1])
        if min((dt[m] < -0.12).sum(), (dt[m] > 0.12).sum()) < 5:
            continue
        t = dt[m]
        y = a[1, m] / np.median(a[1, m])
        out = abs(t) > 0.09
        y = y / np.polyval(np.polyfit(t[out], y[out], 2), t)
        samples.append((j, t, y))
    out = []
    for kind in [0, 1]:
        times = np.concatenate([t for j, t, y in samples if j % 2 == kind])
        flux = np.concatenate([y for j, t, y in samples if j % 2 == kind])
        grid = np.arange(72.7, 74.3, 0.005)

        def fit(i):
            return np.sum((flux - 1 + 0.94 * loss(times, kind, i, cad)) ** 2)

        best = grid[np.argmin([fit(i) for i in grid])]
        out.append([kind, len(times), best, np.mean(1 - flux[abs(times) < 0.018])])
    return np.array(out)
