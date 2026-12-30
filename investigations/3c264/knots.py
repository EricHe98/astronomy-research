"""Resolve candidate knots against a smooth, widening jet."""

import numpy as np
from scipy.optimize import least_squares


def model(x, y, p, n=2, mode="linear"):
    j, s, t, w, h, b0, by = p[:7]
    width = w + (x - 0.4) * h
    bg = b0 + by * y
    z = y - t
    if mode == "cone":
        # Rounded finite jet cross-section, approximating a blurred cylinder.
        jet = (
            j
            * (1 + s * (x - 0.4))
            * np.exp(-0.5 * (z / width) ** 2 - 0.035 * (z / width) ** 4)
        )
    else:
        jet = j * (1 + s * (x - 0.4)) * np.exp(-0.5 * (z / width) ** 2)
    for i in range(n):
        a, u, v, r = p[7 + i * 4 : 11 + i * 4]
        jet += a * np.exp(-0.5 * ((x - u) ** 2 + (y - v) ** 2) / r**2)
    return jet + bg


def fit(x, y, image, n=2, mode="linear", start=None):
    sc = np.percentile(image, 95)
    init = [0.52, -1.3, 0, 0.047, 0.055, 0.0, 0.0]
    lo = [0.0, -3.0, -0.050, 0.03, -0.04, -0.21, -0.7]
    hi = [1.7, 1.0, 0.05, 0.095, 0.16, 0.20, 0.7]
    for i in range(n):
        init.extend([0.55, 0.42 if n == 1 else [0.326, 0.485][i], 0, 0.051])
        lo.extend([0, 0.255 if n == 1 else [0.245, 0.390][i], -0.070, 0.029])
        hi.extend([1.75, 0.57 if n == 1 else [0.463, 0.565][i], 0.070, 0.083])

    def fun(p):
        return (model(x, y, p, n, mode) - image / sc).ravel()

    f = least_squares(
        fun,
        init if start is None else start,
        bounds=(lo, hi),
        x_scale="jac",
        max_nfev=450,
        ftol=1.0e-7,
        xtol=1e-9,
    )
    assert f.success
    a = f.x[7:].reshape(n, 4).copy()
    flux = a[:, 0] * sc * 2 * np.pi * a[:, -1] ** 2
    ids = np.argsort(a[:, 1])
    return a[ids, 1:] * 1e3, flux[ids], sc * np.std(f.fun), f.x
