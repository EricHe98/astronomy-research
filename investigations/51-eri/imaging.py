"""Supplementary constraints from independent imaging and the long baseline."""

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import least_squares

from search import CUT, MJ, MSTAR, PLX, outer, partial, plate, shape, weights

# Balmer et al. arXiv:2611.25120v2 Table 2. East, north offsets in mas.
# SPHERE then five VLTI/GRAVITY(+) epochs. Use the MJD column for dates.
TABLE = np.array(
    [
        [59516.1, 286.4, -231.9, 3.7, 4.2, 0.0],
        [59602.2, 290.82, -218.89, 0.17, 0.37, -0.47],
        [59837.3, 294.55, -178.14, 0.23, 0.36, -0.30],
        [60630.3, 266.43, -24.53, 0.24, 0.26, -0.73],
        [60662.2, 263.64, -17.76, 0.20, 0.26, -0.58],
        [60952.3, 226.13, 42.46, 0.18, 0.24, -0.51],
    ]
)


def imaging(p, ecc=0, phase=0, method="linear", floor=0):
    a = np.zeros((len(TABLE), 7))
    a[:, 0] = TABLE[:, 0] - 49999.5
    # Convert both observations and their covariance to north, east.
    l = block_diag(
        *[
            np.linalg.cholesky(
                np.array([[n * n, n * e * r], [n * e * r, e * e]])
                + np.eye(2) * floor**2
            )
            for e, n, r in TABLE[:, 3:]
        ]
    )
    w = np.linalg.inv(l)
    dt = (a[:, 0] - 10400) / 365.25
    if method in ("linear", "quadratic"):
        xx = np.vander(dt, 3 if method == "quadratic" else 2)
        known = outer(a)[1]
    elif method == "orbit":
        # Free all four projected orbital coefficients of b, preserving
        # the period, eccentricity and periastron phase of the relative fit.
        xx = outer(a)[1]
        known = 0
    else:
        raise ValueError(method)
    q = np.linalg.qr(w @ np.kron(xx, np.eye(2)))[0]
    y = partial(w @ (TABLE[:, [2, 1]] - known).ravel(), q)
    k = -partial(w @ np.kron(shape(a[:, 0], p, ecc, phase), np.eye(2)), q)
    return y, k


def orbit_refit(v):
    """Fit a new three-dimensional Keplerian arc to Table 2 alone.

    Hold distance and GM fixed to the published relative fit to avoid
    an arbitrary distance-mass degeneracy. Fit local visual geometry.
    """
    from search import orient

    a = np.zeros((len(TABLE), 7))
    a[:, 0] = TABLE[:, 0] - 49999.5
    l = block_diag(
        *[
            np.linalg.cholesky([[n * n, n * e * r], [n * e * r, e * e]])
            for e, n, r in TABLE[:, 3:]
        ]
    )
    observed = TABLE[:, [2, 1]] + shape(a[:, 0], *v[:3]) @ v[3:].reshape(2, 2)

    def residual(theta):
        sma, e, inc, w, node, pa = theta
        inc, w, node, pa = np.deg2rad([inc, w, node, pa])
        ci = np.cos(inc)
        f = np.arctan2(np.sin(pa - node) / ci, np.cos(pa - node)) - w
        E = np.arctan2(np.sqrt(1 - e * e) * np.sin(f), e + np.cos(f))
        period = 365.25 * np.sqrt(sma**3 / MSTAR)
        phase = (E - e * np.sin(E)) / (2 * np.pi) + (CUT - 8849.5) / period
        predicted = (
            PLX
            * sma
            * shape(a[:, 0], period, e, phase)
            @ orient(node, ci, w).reshape(2, 2)
        )
        return np.linalg.solve(l, (observed - predicted).ravel())

    z = least_squares(
        residual,
        [9.36, 0.574, 152.6, 58.4, 37.1, 142.2],
        x_scale="jac",
        bounds=([6, 0.01, 95, -120, -120, 90], [15, 0.96, 179, 250, 250, 180]),
        max_nfev=1000,
    )
    assert z.success
    return z.cost * 2, z.x


def compare(v):
    result = []
    for method in ["linear", "quadratic", "orbit"]:
        y, k = imaging(*v[:3], method=method)
        result.append([y @ y, np.sum((y - k @ v[3:]) ** 2)])
    result.append([orbit_refit(np.r_[v[:3], np.zeros(4)])[0], orbit_refit(v)[0]])
    return np.array(result)


def slopes(a):
    e = weights(a, 0.10)
    return (np.linalg.pinv(plate(a) / e[:, None]) @ (a[:, 7] / e))[2:4][::-1]


def baseline(a, mass=4):
    v = a.copy()
    v[:, 7] = outer(a, mass)[0]
    # Estimate baseline effect using independently centered published
    # Hipparcos and EDR3 epochs for east and north. Ignore mission averaging.
    mjd = np.array([48225.7, 48156.6, 57300.6, 57337.3])
    t = np.zeros((4, 7))
    t[:, 0] = mjd - 49999.5
    vstar = -mass / (MSTAR * MJ + mass) * outer(t)[1][np.arange(4), [1, 0, 1, 0]]
    long = (vstar[2:] - vstar[:2]) / ((mjd[2:] - mjd[:2]) / 365.25)
    return slopes(v), long
