"""Translate the observed patterns and test fixed substructures with variable intensity."""

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, spline_filter
from scipy.optimize import least_squares, nnls

from align import SCALE, X, Y

# Axial, transverse limits for each pattern. Adjacent features are not independent.
BOX = {
    "D": (2.42, 4.36, -0.32, 0.30),
    "E": (5.62, 6.69, -0.278, 0.25),
    "F": (7.99, 9.08, -0.31, 0.27),
    "DE": (2.53, 3.06, -0.18, 0.23),
    "DM": (3.28, 3.82, -0.3, 0.04),
    "DW": (3.8, 4.31, -0.14, 0.21),
    "EE": (5.73, 6.15, -0.045, 0.20),
    "EW": (6.105, 6.62, -0.255, -0.032),
    "FE": (8.03, 8.53, -0.27, 0.10),
    "FM": (8.54, 8.92, -0.27, 0.18),
    "I": (10.77, 11.36, -0.22, 0.16),
    "local": (5.79, 6.08, -0.58, -0.33),
}


def select(k):
    l, r, b, t = BOX[k]
    return (X >= l) & (X <= r) & (Y >= b) & (Y <= t)


def blur(h, inst, scale=0.065):
    # Approximate PSF sigma in arcsec. Bring images to a common working resolution.
    width = {"pc": 0.050, "acs": 0.043, "uvis": 0.036, "nircam": 0.020}[inst]
    s = np.sqrt(scale**2 - width**2) / SCALE
    return gaussian_filter(np.nan_to_num(h), s)


def profile(im, k, base=0.25):
    u = select(k)
    vals = im[u]
    # Fixed window. Subtract a low local level and taper the faintest flux.
    v = vals - np.percentile(vals, 10)
    w = np.maximum(0, v - base * max(v))
    return np.array([np.average(g[u], weights=w) for g in (X, Y)])


def peak(im, k):
    u = select(k)
    j, i = np.unravel_index(np.argmax(np.where(u, im, -np.inf)), im.shape)
    z = im[j - 1 : j + 2, i - 1 : i + 2]
    dx, dy = np.gradient(z)[::-1]
    jac = np.array([dx[1, 1], dy[1, 1]])
    hess = np.array(
        [
            [
                z[1, 2] + z[1, 0] - 2 * z[1, 1],
                (z[2, 2] + z[0, 0] - z[2, 0] - z[0, 2]) / 4,
            ],
            [0, z[0, 1] + z[2, 1] - 2 * z[1, 1]],
        ]
    )
    hess[1, 0] = hess[0, 1]
    origin = np.array([X[j, i], Y[j, i]])
    if np.linalg.eigvalsh(hess)[-1] >= 0 or z.max() > z[1, 1]:
        return np.full(2, np.nan)
    return origin - SCALE * np.linalg.solve(hess, jac)


class Compare:
    def __init__(self, template, target, k, blocks=False, plane=False):
        mask = select(k)
        # Do not bring the neighboring cluster into the E template as it moves.
        if k in ["E", "EW", "EE"]:
            template = np.where(np.hypot(X - 5.95, Y + 0.45) < 0.145, 0, template)
        self.ij = np.array(np.where(mask))
        self.plane = None
        if plane:
            # Remove the two local background slopes from both data and template.
            basis = np.column_stack([X[mask], Y[mask]])
            self.plane = np.linalg.qr(basis - basis.mean(axis=0))[0]
        self.set_target(target)
        self.blocks = blocks
        if blocks:
            self.models = [spline_filter(u) for u in pieces(template, k)]
        else:
            self.models = [spline_filter(template)]

    def set_target(self, target):
        self.data = target[tuple(self.ij)]
        self.z = self.data - self.data.mean()
        if self.plane is not None:
            self.z -= self.plane @ (self.plane.T @ self.z)
        self.norm = np.linalg.norm(self.z)

    def error(self, shift):
        at = self.ij - shift[::-1, None] / SCALE
        t = np.column_stack(
            [map_coordinates(h, at, order=3, prefilter=False) for h in self.models]
        )
        t -= t.mean(axis=0)
        if self.plane is not None:
            t -= self.plane @ (self.plane.T @ t)
        if self.blocks:
            c = nnls(t, self.z)[0]
        else:
            c = np.array([max(0, t[:, 0] @ self.z / (t[:, 0] @ t[:, 0]))])
        return (self.z - t @ c) / self.norm

    def score(self, ds=0, dt=0):
        r = self.error(np.array([ds, dt]))
        return r @ r

    def fit(self):
        starts = np.arange(-4, 5) * 0.05
        if self.blocks:
            starts = starts[::2]
        x0 = starts[np.argmin([self.score(s) for s in starts])]
        o = least_squares(
            self.error, [x0, 0], bounds=([-0.25, -0.12], [0.25, 0.12]), ftol=1e-7
        )
        assert o.success
        return np.r_[o.x, o.fun @ o.fun, self.score()]


def pieces(im, k):
    # Partition the baseline into smooth positive spatial weights summing to unity.
    anchors = {
        "E": [(5.83, 0.08), (6.03, 0.04), (6.24, -0.10), (6.43, -0.11)],
        "F": [(8.25, -0.1), (8.45, -0.06), (8.7, -0.07), (8.99, 0.14)],
        "D": [(2.74, 0.04), (3.0, 0.01), (3.61, -0.15), (4.0, 0)],
    }[k]
    logs = np.array(
        [-0.5 * ((X - x) ** 2 + (Y - y) ** 2) / 0.108**2 for x, y in anchors]
    )
    p = np.exp(logs - logs.max(axis=0))
    return im * (p / p.sum(axis=0))


def displacement(first, second, k):
    fit = Compare(first, second, k).fit()
    return np.r_[
        fit[:2] * 1000,
        fit[2:],
        (profile(second, k) - profile(first, k)) * 1000,
        (peak(second, k) - peak(first, k)) * 1000,
    ]
