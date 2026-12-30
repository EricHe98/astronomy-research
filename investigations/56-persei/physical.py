"""Physical constraints. The semimajor axis is the larger singular value."""

import numpy as np
from scipy.optimize import least_squares
from orbit import geometry, design


def constrained(fit, solution, mass=None, m1=None, face=False):
    # Use the mass to fix the reflex fraction exactly instead of adding a
    # tight Gaussian penalty. Profile position and velocity at every step.
    base = fit.base[:, :4]
    p0, b0 = solution[1:3]
    z0 = np.r_[p0[:3], b0[4:]]
    if face:
        # retrograde face-on ellipse before projection
        z0 = z0[:6]

    def solve(z, details=False):
        p, e, m, plx = z[:4]
        mat = z[4:]
        if face:
            mat = np.r_[mat, -mat[1], mat[0]]
        a = np.linalg.svd(mat.reshape(2, 2), compute_uv=False)[0]
        mt = (a / plx) ** 3 / p**2
        frac = mass / mt - fit.light if mass is not None else 1 - m1 / mt - fit.light
        pars = np.array([p, e, m, frac])
        X = fit.matrix(pars)
        v = fit.y - X[:, 4:] @ np.r_[plx, mat]
        W = fit.err
        b = np.linalg.lstsq(X[:, :4] / W[:, None], v / W, rcond=None)[0]
        r = (v - X[:, :4] @ b) / W
        if details:
            coef = np.r_[b, plx, mat]
            return r @ r, pars, coef, geometry(pars, coef, fit.light)
        return r

    result = least_squares(
        solve,
        z0,
        bounds=(
            [3.0, 0, -2.0, 1] + [-3000.0] * (len(z0) - 4),
            [150.0, 0.92, 2.0, 100] + [3000.0] * (len(z0) - 4),
        ),
        x_scale="jac",
        max_nfev=1000,
    )
    if not result.success:
        raise ValueError(result.message)
    return solve(result.x, True)
