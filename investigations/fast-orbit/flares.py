"""Single-band flare shapes provide a separate check on repeated wind encounters."""

import numpy as np
from velocity import cycles, TWOPI
from scipy.optimize import minimize_scalar


def waves(n, H=8):
    a = TWOPI * n[:, None] * np.arange(1, H + 1)
    return np.c_[np.cos(a), np.sin(a)]


class Days:
    def __init__(self, d, minrows=24):
        # Identical membership and weights across ephemerides.
        t, y, e = d.T
        g = np.floor((t - 53531.65) / 41.48 + 0.5)
        _, j, num = np.unique(g, return_inverse=True, return_counts=True)
        self.used = keep = num[j] >= minrows
        self.t = t[keep]
        self.blocks, self.idx = np.unique(g[keep], return_inverse=True)
        self.mu = np.bincount(self.idx, self.t) / np.bincount(self.idx)
        self.y = self.center(y[keep])
        self.yy = np.bincount(self.idx, self.y**2)

    def center(self, v):
        return v - (np.bincount(self.idx, v) / np.bincount(self.idx))[self.idx]

    def ref(self, p, h=8):
        F = shape(self, p, h)
        return np.linalg.lstsq(F, self.y, rcond=None)[0]

    def score(self, p, coeff, dt=0):
        v = self.center(waves(cycles(self.t - dt, *p), len(coeff) // 2) @ coeff)
        vx = np.bincount(self.idx, self.y * v)
        vv = np.bincount(self.idx, v * v)
        return self.yy - np.maximum(vx, 0) ** 2 / vv

    def compare(self, p, coeff):
        cost = self.score(p, coeff)
        r = minimize_scalar(
            lambda dt: self.score(p, coeff, dt).sum(), bounds=(-4, 4), method="bounded"
        )
        u = np.linspace(-0.22, 0.05, 4001)
        lag = u[np.argmax(waves(u, len(coeff) // 2) @ coeff)] * p[1]
        return cost, r.x, lag


def shape(d, p, h):
    X = waves(cycles(d.t, *p), h)
    return np.stack([d.center(y) for y in X.T], axis=1)


def recurrence(d, h=8, days=365.25):
    # No pulse parameters or ephemeris priors. Profile a common Fourier shape with a free DC per orbit.
    from blocks import cluster, group, jacobian
    from scipy.optimize import least_squares

    def predict(z):
        return (53531.65, 41.48 + 0.001 * z[0], z[1])

    def fn(z, design=False):
        X = shape(d, predict(z), h)
        b = np.linalg.lstsq(X, d.y, rcond=None)[0]
        if design:
            return X, b
        return d.y - X @ b

    def jac(z):
        X, b = fn(z, True)
        return jacobian(lambda p: d.y - shape(d, predict(p), h) @ b, z, [0.001, 0.001])

    opt = least_squares(fn, np.zeros(2), jac=lambda z: jacobian(fn, z, [0.001, 0.001]))
    assert opt.success
    X, b = fn(opt.x, True)
    A = np.column_stack([jac(opt.x), -X])
    s, _ = cluster(opt.fun, A, group(d.mu, days)[d.idx])
    return predict(opt.x), s[:2] * [0.001, 1.0], np.sum(opt.fun**2)


def yearly(d, p, c, length=730.5):
    # Shift the fixed flare template separately in each date range.
    from blocks import group

    j = group(d.mu, length, 53416)
    out = []
    for k in np.unique(j):
        mask = j == k
        if mask.sum() < 4:
            continue
        fn = lambda dt: d.score(p, c, dt)[mask].sum()
        best = minimize_scalar(fn, bounds=(-4, 4), method="bounded").x
        # linearized uncertainty of shift with orbit-level clustering
        val = lambda dt: d.score(p, c, dt)[mask]
        u = (val(best + 0.01) - val(best - 0.01)) / 0.02
        den = (fn(best + 0.01) + fn(best - 0.01) - 2 * fn(best)) / 0.0001
        out.append([np.mean(d.mu[mask]), mask.sum(), best, np.linalg.norm(u) / den])
    return np.array(out)
