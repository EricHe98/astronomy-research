"""Quadratic limb darkening with numerical annular integration and finite exposures."""

from functools import lru_cache
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import cumulative_trapezoid

K = (0.07759, 0.07595)
KEPLER = (0.351, 0.269)
TESS = (0.27, 0.26)
PAPER = np.loadtxt("prediction.csv", delimiter=",", skiprows=1)
BASE = np.array(
    [PAPER[(PAPER[:, 0] == j) & (PAPER[:, 1] < 80), 4:].mean(axis=0) for j in range(2)]
)


@lru_cache(24)
def flux_table(k, u, v):
    # Integrate partially occulted rings. For z < k add the full inner disc.
    z = np.linspace(1.0e-7, 1 + k, 4001)
    rmin = np.abs(z - k)
    rmax = np.minimum(z + k, 1.0)
    t, w = np.polynomial.legendre.leggauss(36)
    r = (rmin[:, None] + rmax[:, None]) / 2 + (rmax - rmin)[:, None] * t / 2
    a = np.arccos(
        np.clip((z[:, None] ** 2 + r * r - k * k) / (2 * z[:, None] * r), -1, 1)
    )
    d = 1 - np.sqrt(1 - r * r)
    area = (a * r * (1 - u * d - v * d * d)) @ w * (rmax - rmin)
    r0 = np.maximum(k - z, 0)
    area += (
        2
        * np.pi
        * (
            (1 - u - v) * r0**2 / 2
            + (u + 2 * v) * (1 - (1 - r0 * r0) ** 1.5) / 3
            - v * (r0**2 / 2 - r0**4 / 4)
        )
    )
    return z, area / (np.pi * (1 - u / 3 - v / 6)) * 1000


def profile(j, dur, limb=TESS, geometry="chord", k=None):
    if k is None:
        k = K[j]
    b, t0 = BASE[j]
    r = 1 + k
    if geometry == "chord":
        b = np.sqrt(max(0, r * r - (r * r - b * b) * (dur / t0) ** 2))
    elif geometry != "stretch":
        b = float(geometry)
    x = np.linspace(0.0, 1.0, 641)
    z = np.sqrt(b * b + (r * r - b * b) * x * x)
    loss = np.interp(z, *flux_table(k, *limb))
    return x * dur / 2, cumulative_trapezoid(loss, x, initial=0) * dur / 2


def signal(t, exp, curve):
    def I(a):
        return np.sign(a) * np.interp(np.abs(a), *curve)

    return (I(t + exp / 2) - I(t - exp / 2)) / exp


def one(t, y, exp, j, limb=KEPLER, geometry="chord", order=1):
    X = np.vander(t / 9, order + 1, increasing=True)

    def calc(par, est=False):
        mid, dur = par
        loss = signal(t - mid, exp, profile(j, dur, limb, geometry))
        A = np.column_stack((X, -loss))
        beta = np.linalg.lstsq(A, y, rcond=None)[0]
        if est:
            return beta
        return y - A @ beta

    fit = least_squares(
        calc, [0, BASE[j, 1]], bounds=([-0.75, 2.4], [0.75, 6.2]), diff_step=1e-5
    )
    assert fit.success
    scale = np.sqrt(np.sum(fit.fun**2) / (len(y) - order - 4))
    err = scale * np.sqrt(np.diag(np.linalg.pinv(fit.jac.T @ fit.jac)))
    return [*fit.x, *err, calc(fit.x, True)[-1], scale]
