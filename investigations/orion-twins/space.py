"""Linear extraction in crowded Orion. Neighbor positions are fixed to Gaia."""

import numpy as np
from scipy.ndimage import gaussian_filter1d, map_coordinates
from obtain import cube, near, prf


def kernel(ccd, col, row):
    # Surrounding 512 px sampling nodes, bilinear on the detector.
    def brackets(nodes, u):
        i = np.searchsorted(nodes, u)
        lo, hi = nodes[i - 1 : i + 1]
        return [(lo, (hi - u) / (hi - lo)), (hi, (u - lo) / (hi - lo))]

    return sum(
        a * b * prf(ccd, i, j)
        for i, a in brackets([1, 513, 1025, 1536, 2048], row)
        for j, b in brackets([45, 557, 1069, 1580, 2092], col)
    )


def extract(name, s):
    t, f, q, xy, w, ccd, zero = cube(name, s)
    good = (q == 0) & np.isfinite(t) & np.isfinite(f).all((1, 2))
    t = t[good]
    f = f[good].astype(float)
    y, x = np.indices(f.shape[1:]).reshape(2, -1)
    r = np.hypot(x - xy[0], y - xy[1])
    dt = np.median(np.diff(t))
    # Smooth on the time axis with actual cadence gaps kept as holes.
    grid = np.rint((t - t[0]) / dt).astype(int)

    def hp(z):
        g = np.zeros((grid[-1] + 1, z.shape[1]))
        g[grid] = z
        wt = np.zeros(len(g))
        wt[grid] = 1
        return (
            z
            - gaussian_filter1d(g, 0.45 / dt, axis=0)[grid]
            / gaussian_filter1d(wt, 0.45 / dt)[grid, None]
        )

    assert len(set(grid)) == len(grid)
    d = hp(f.reshape(len(t), -1))
    X = d[:, r > 3.0]
    X -= np.median(X, 0)
    X /= np.median(np.abs(X), 0) + 0.3
    u, sv, v = np.linalg.svd(X, full_matrices=False)
    W = np.column_stack([np.ones(len(t)), u[:, :10]])
    corr = d - W @ np.linalg.lstsq(W, d, rcond=None)[0]
    tab = kernel(ccd, *(zero + xy))

    def point(xy):
        return map_coordinates(
            tab, [58 + 9 * (y - xy[1]), 58 + 9 * (x - xy[0])], order=1
        )

    p = point(xy)
    stars = near(name)
    nx, ny = w.world_to_pixel_values(stars.ra, stars.dec)
    dr = np.hypot(nx - xy[0], ny - xy[1])
    select = (dr > 0.3) & (dr <= 4) & (stars.G < 18.5)
    pos = np.column_stack([nx, ny])[select]
    Q = np.array([point(z) for z in pos])
    body = r <= 4.0
    H = np.vstack([p, Q, np.ones_like(p), x - xy[0], y - xy[1]])[:, body]
    wt = np.zeros(len(p))
    wt[body] = np.linalg.pinv(H, rcond=1e-4)[:, 0]
    flux = corr @ wt
    simple = corr @ p / (p @ p)
    return t, np.column_stack([flux, simple, d @ wt]), corr, p, Q, pos, xy, wt
