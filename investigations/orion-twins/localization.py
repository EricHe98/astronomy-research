"""Stacked loss of light at the two eclipse phases, per pixel."""

from geometry import shape
import numpy as np
from scipy.ndimage import shift
from scipy.optimize import least_squares


def difference(t, img, events):
    maps = []
    for row in events.itertuples():
        h = (t - row.c) * 24
        k = abs(h) <= 12
        base = np.vander(h[k], 2)
        sh = shape(
            (h[k] - row.oc) / 0.945, row.j, 220, dt=24 * np.median(np.diff(t)) / 0.945
        )
        maps.append(
            -np.linalg.lstsq(np.column_stack([base, sh]), img[k], rcond=None)[0][-1]
        )
    return np.array(maps)


def locate(m, p, Q, pos, xy):
    y, x = np.indices((15, 15)).reshape(2, -1)
    r = np.hypot(x - xy[0], y - xy[1])
    k = r <= 3.5
    H = np.vstack([np.ones_like(p), x - xy[0], y - xy[1], Q])[:, k].T

    def resid(x):
        return x - H @ np.linalg.lstsq(H, x, rcond=1e-4)[0]

    def fit(z):
        v = shift(p.reshape(15, 15), z[1:][::-1], order=3).ravel()
        return resid(m[k] - v[k] * z[0])

    ls = least_squares(fit, [7.0, 0.0, 0.0], bounds=([0, -1, -1], [50, 1, 1]))
    return np.r_[
        ls.x,
        np.linalg.norm(ls.x[1:]),
        np.min(np.linalg.norm(pos - xy, axis=1)),
        np.linalg.norm(resid(m[k])),
        np.linalg.norm(ls.fun),
    ]
