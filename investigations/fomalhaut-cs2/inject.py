"""Add empirical stars at matched locations in each exposure before subtraction."""

import numpy as np
from scipy.ndimage import map_coordinates

from differential import cross, field
from webb import C, window

JS = [7, 8, 5, 6, 3, 4, 1, 2, 102]


def places():
    # Grid with an independent, common subpixel phase per sky site.
    y, x = np.mgrid[-132:133:22, -154:45:22]
    p = np.c_[x.ravel(), y.ravel()]
    p = p[np.linalg.norm(p, axis=1) > 24]
    return 30 * (p + np.random.default_rng(7314).uniform(-0.5, 0.5, p.shape))


def implant(j):
    a, xy, m = window(j)
    flux = [0.075, 0.097, 0.15, 0.29][(min(j, 8) - 1) // 2]
    with np.load(C / f"web-{j}.npz") as h:
        ref = h["anchor"]
    i, l = np.mgrid[-10:11, -10:11]
    for layer, star, point in zip(a, ref, xy, strict=True):
        star = np.nan_to_num(star)
        v, u = np.unravel_index(star.argmax(), star.shape)
        x0, y0 = u - 10, v - 10
        for _ in range(10):
            wt = np.maximum(star, 0) * np.exp(
                -((i - y0) ** 2 + (l - x0) ** 2) / (2 * 1.5**2)
            )
            x0 = (l * wt).sum() / wt.sum()
            y0 = (i * wt).sum() / wt.sum()
        star /= star[(l - x0) ** 2 + (i - y0) ** 2 <= 7**2].sum()
        for x, y in places() @ m.T + point:
            u, v = np.rint([x, y]).astype(int)
            assert (
                u >= 10
                and u + 10 < layer.shape[1]
                and v >= 10
                and v + 10 < layer.shape[0]
            )
            patch = map_coordinates(
                star, [i + 10 + y0 - (y - v), l + 10 + x0 - (x - u)], order=3
            )
            layer[v + i, u + l] += patch * flux / 0.02222
    return a, xy, m


def transfer(j):
    v, e, m = cross(j, provider=implant)
    return field(j, v, e, m)
