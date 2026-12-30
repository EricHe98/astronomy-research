"""Joint relative and absolute astrometry by separable least squares."""

import numpy as np
from scipy.optimize import least_squares
from calibrate import YEAR, REF, CUT, phi, plate, xy, noise

# WFPC2 F170W and WFC3 F218W. Barstow et al. Table 3, Zhang et al.
# Table 3. For the partly saturated gyro visit adopt 20 mas per axis.
HST = np.array(
    [
        [51468.98, 390, 306.29, 20, 20],
        [52647.19, 412, 288.56, 15, 15],
        [52987.21, 402.4, 280.41, 15, 15],
        [55985.91, 215.9, 191.49, 10, 10],
    ]
)


def en(h):
    return h[:, 1, None] * np.column_stack(
        [np.sin(np.deg2rad(h[:, 2])), np.cos(np.deg2rad(h[:, 2]))]
    )


def pair(p, t):
    # time of periastron relative to reference epoch in cycles
    return xy(np.asarray(t), p[0] * YEAR, p[1], -2 * np.pi * p[2])


def design(p, t):
    x, y = pair(p, t).T
    o = np.zeros(len(t))
    return np.stack([np.c_[x, y, o, o], np.c_[o, o, x, y]], axis=1)


def geometry(p, b, light=0.0007):
    H = b[5:].reshape(2, 2)
    a, minor = np.linalg.svd(H, compute_uv=False)
    i = np.degrees(np.arccos(np.clip(-np.linalg.det(H) / a**2, -1, 1)))
    total = (a / b[4]) ** 3 / p[0] ** 2
    mass = total * (p[3] + light)
    return np.array(
        [p[0], p[1], p[2] * p[0] * YEAR + REF, p[3], b[4], a, i, total - mass, mass]
    )


def gravity(d, acc=0.030):
    # East, north. Distant pair at PA ~13 deg.
    direction = np.array([np.sin(np.deg2rad(13)), np.cos(np.deg2rad(13))])
    return 0.5 * acc * ((d.mjd.values - REF) / YEAR) ** 2 * (phi(d) @ direction)


class Fit:
    def __init__(self, d, h=HST, floor=0.30, acc=0.030, light=0.0007, weight=None):
        self.d = d
        self.t = d.mjd.values
        self.scans = phi(d)
        self.H = h
        self.base = plate(d)
        self.unc = noise(d, floor)
        self.f = floor
        self.acc = acc
        self.light = light
        self.r = d.al.values - gravity(d, acc)
        self.y = np.r_[self.r, en(h).ravel()]
        self.err = np.r_[self.unc, h[:, 3:].ravel()]
        if weight is not None:
            self.err /= weight

    def matrix(self, p):
        orbit = -p[3] * np.einsum("ij,ijk->ik", self.scans, design(p, self.t))
        rel = design(p, self.H[:, 0]).reshape(-1, 4)
        return np.vstack([np.c_[self.base, orbit], np.c_[np.zeros((len(rel), 5)), rel]])

    def residual(self, p, details=False):
        A = self.matrix(p)
        b = np.linalg.lstsq(A / self.err[:, None], self.y / self.err, rcond=1e-12)[0]
        r = (self.y - A @ b) / self.err
        if details:
            return r, b, geometry(p, b, self.light)
        return r

    def fit(self, x0=None):
        if x0 is None:
            x0 = [28, 0.4, -0.08, 0.2]
        r = least_squares(
            self.residual,
            x0,
            bounds=([3.0, 0, -2.0, 0.005], [150.0, 0.92, 2.0, 0.9]),
            x_scale="jac",
            ftol=1e-10,
            xtol=1e-10,
        )
        v, b, q = self.residual(r.x, True)
        return v @ v, r.x, b, q

    def search(self, n=55, seed=5612):
        rng = np.random.default_rng(seed)
        seeds = np.column_stack(
            [
                np.exp(rng.uniform(np.log(4), np.log(110), n)),
                rng.uniform(0.04, 0.81, n),
                rng.uniform(-0.5, 0.5, n),
                rng.uniform(0.07, 0.49, n),
            ]
        )
        results = [self.fit(v) for v in [None, *seeds]]
        return sorted(results, key=lambda x: x[0])


def predict(d, sol, acc=0.03):
    _, p, b, _ = sol
    H = b[5:].reshape(2, 2)
    return -p[3] * np.sum((pair(p, d.mjd.values) @ H.T) * phi(d), axis=1) + gravity(
        d, acc
    )


def relative(t, sol):
    _, p, b, _ = sol
    return pair(p, t) @ b[5:].reshape(2, 2).T
