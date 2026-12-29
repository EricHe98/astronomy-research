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


def disks(lighter_behind):
    return (2.53, 2.68, 0.448) if lighter_behind else (2.68, 2.53, 0.493)


def loss(t, j, inc, cad, u=0.35, scale=1.0, es=0.00674, rv_order=True):
    # The measured RV slope and published prose disagree on the occulted disk.
    r1, r2, f = disks((j % 2 == 0) == rv_order)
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


def incl(a, e, u=0.35, scale=1.0, dilute=0.94, col=1, es=0.00674, rv_order=True):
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
            y - (z + b * t + d * t**2) * (1 - dilute * loss(t - c, j, i, cad, u, scale, es, rv_order))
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


def early(a, rv_order=True):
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
            return np.sum((flux - 1 + 0.94 * loss(times, kind, i, cad, rv_order=rv_order)) ** 2)

        best = grid[np.argmin([fit(i) for i in grid])]
        out.append([kind, len(times), best, np.mean(1 - flux[abs(times) < 0.018])])
    return np.array(out)


def shape_data(raw, v, col=1):
    """Measure central flux loss and half-width without a fitted eclipse shape."""
    rows = []
    for s, cycle, t, oc in v[:, :4]:
        a = raw[f"v{int(s)}"]
        time = a[0] - (t + oc / DAY)
        use = (a[7] == 0) & (abs(time) < 0.40) & np.isfinite(a[col])
        t, y = time[use], a[col, use]
        outer = abs(t) > 0.21
        if min(sum(t < -0.21), sum(t > 0.21)) < 10 or sum(abs(t) < 10 / DAY) < 4:
            rows.append([np.nan, np.nan])
            continue
        d = 1 - y / np.polyval(np.polyfit(t[outer], y[outer], 2), t)
        rows.append(width(t * DAY, d, max_gap=6))
    return np.array(rows).T


def width(t, d, max_gap):
    depth = d[abs(t) < 10].mean()
    half = []
    for sign in [-1, 1]:
        side = np.flatnonzero((t * sign > 0) & (d >= depth / 2))
        if not len(side):
            return depth, np.nan
        j = side[np.argmax(abs(t[side]))]
        i = j + sign
        if not 0 <= i < len(t) or abs(t[i] - t[j]) > max_gap:
            return depth, np.nan
        half.append(sign * (t[j] + (t[i] - t[j]) * (d[j] - depth / 2) / (d[j] - d[i])))
    return depth, np.mean(half)


def shape_model(v, orbit, rv_order=True, **kw):
    """Trace the two stellar disks on the sky. No fit to observed depths or times."""
    from orbits import numerical

    k, t, xyz = numerical(orbit, trace=True, **kw)
    even = k % 2 == 0
    np.testing.assert_array_equal(xyz[2, :, len(t) // 2] > 0, even)
    out = []
    for j in v[:, 1].astype(int) - k[0]:
        r, other, light = disks(even[j] == rv_order)
        grid, area, mu = overlap(other / r)
        z = np.hypot(*xyz[:2, j]) / r
        d = light * np.interp(z, grid, (0.65 * area + 0.35 * mu) / (1 - 0.35 / 3), right=0)
        # Convolve at the 200 s cadence before measuring central depth and half-width.
        d = np.mean([np.interp(t + shift * 200 / 540, t, d) for shift in range(-4, 5)], 0)
        out.append(width(t, d, max_gap=1))
    return np.array(out).T
