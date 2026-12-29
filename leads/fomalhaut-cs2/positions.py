"""Common location search and empty-field controls."""

import numpy as np
from scipy.ndimage import map_coordinates

from stis import PIX, fit, score

H25 = np.array([-9611.0, 8627.0])
W25 = np.array([-9610.0, 8619.0])
W26 = np.array([-9623.0, 8732.0])


def sites(target, forecast, pix=PIX):
    # Parallel translations of the SAME search footprint. Start on integer
    # pixels, preserving the subpixel phases of the forecasts.
    dx, dy = (forecast - target) / pix
    n = int(np.ceil(150 / pix))
    ix, iy = np.rint(target / pix).astype(int)
    yy, xx = np.mgrid[-n - 1 : int(np.ceil(dy)) + n + 2, -n - 2 : n + 3]
    d = np.stack([xx + ix, yy + iy], axis=-1)
    # The circular prediction is inside this stadium. Include the entire arc.
    u = d - target / pix
    f = np.clip((u @ np.array([dx, dy])) / (dx * dx + dy * dy), 0.0, 1.0)
    inside = np.linalg.norm(u - f[..., None] * [dx, dy], axis=-1) <= 150 / pix
    belt = (
        [-15.0, 217.0]
        if dy * pix > 260
        else ([-10.0, 140.0] if dy * pix < 209 else [-10.0, 145.0])
    )
    inside |= np.linalg.norm(u * pix - belt, axis=-1) <= 150
    return d[inside]


def trials(im, target, forecast):
    z = score(im)
    xy = sites(target, forecast)
    i, j = np.rint(target[::-1] / PIX + 326).astype(int)
    xx, yy = xy.T + 326
    k = np.nanargmax(z[yy, xx])
    pos = fit(im, yy[k], xx[k])
    y, x = np.mgrid[32:621:14, 32:621:10]
    use = (x - j) ** 2 + (y - i) ** 2 > 25**2
    x, y = x[use], y[use]
    tab = z[yy[:, None] + y - i, xx[:, None] + x - j]
    valid = np.isfinite(tab).all(0)
    null = tab[:, valid].max(0)
    return {
        "forced": map_coordinates(
            z, [(forecast[1:] / PIX + 326), (forecast[:1] / PIX + 326)], order=1
        )[0],
        "pos": pos,
        "peak": z[yy[k], xx[k]],
        "coverage": np.isfinite(z[yy, xx]).sum(),
        "area": len(xx),
        "null": null,
        "exceed": (null >= z[yy[k], xx[k]]).sum(),
        "count": len(null),
    }
