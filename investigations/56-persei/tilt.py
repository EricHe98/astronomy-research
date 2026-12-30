"""Profile masses using a smooth 3D rotation, even for a face-on orbit."""

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation
from calibrate import YEAR, REF, plate, phi
from orbit import geometry, gravity, pair
from velocity import component


def start(sol, sign=1):
    c, p, b, q = sol
    h = b[5:].reshape(2, 2)
    theta = np.arctan2(h[1, 0] - h[0, 1], h[0, 0] + h[1, 1])
    axis = np.linalg.svd(h)[0][:, 0]
    tilt = axis * sign * np.radians(180 - q[6])
    # The sky search permits multiple numerical copies of each cycle.
    # Seed the narrower physical profile at the nearest periastron.
    phase = p[2] - np.rint(p[2])
    return np.r_[p[:2], phase, b[4], q[5], theta, tilt, p[3]]


def orient(z):
    period, e, phase, plx, axis, theta, rx, ry = z[:8]
    return (
        axis
        * (
            Rotation.from_rotvec([rx, ry, 0]) * Rotation.from_rotvec([0, 0, theta])
        ).as_matrix()[:, :2]
    )


def profile(
    f,
    sol,
    mass=None,
    m1=None,
    v=None,
    u=None,
    sign=1,
    frame=(1.0, 0.4),
    vfloor=0.45,
    rate=None,
    hipscale=1.3,
    persp=True,
    initial=None,
):
    # Joint absolute/relative model. Analytically eliminate the four barycentre
    # terms, offsets of the Hipparcos reference frame and the RV zero point.
    z0 = start(sol, sign) if initial is None else initial.copy()
    free = mass is None and m1 is None
    if not free:
        z0 = z0[:8]
    X = f.base[:, :4]
    Y = f.y[: len(X)]
    err = f.err[: len(X)]
    obs = len(X)
    if u is not None:
        # Perspective acceleration at -31 km/s and 42 pc. Astrometric
        # shift over 26 years ~0.04 mas. Do not add to Gaia a second time.
        uh = plate(u)
        dt = (u.mjd.values - REF) / YEAR
        cor = (
            (phi(u) @ np.array([48.0, -72.0])) * 31 / 42 * 1.02271e-6 * dt**2
            if persp
            else 0.0
        )
        y = u.along.values - gravity(u, f.acc) - cor
        Y = np.r_[Y, y, np.zeros(4)]
        err = np.r_[err, u.err.values * hipscale, np.repeat(frame, 2)]
        ux = np.c_[phi(u), phi(u) * ((u.mjd.values - 51544.5) / YEAR + 8.75)[:, None]]
        X = np.block(
            [[X, np.zeros((obs, 4))], [uh[:, :4], ux], [np.zeros((4, 4)), np.eye(4)]]
        )
    fitx = np.linalg.pinv(X / err[:, None])
    if v is not None:
        w = np.hypot(vfloor, v.radial_velocity_error.values)
        B = (
            np.ones((len(v), 1))
            if rate is not None
            else np.c_[np.ones(len(v)), v.bend.values]
        )
        fitv = np.linalg.pinv(B / w[:, None])

    def calc(z, details=False):
        period, e, phase, plx, axis = z[:5]
        mat = orient(z)
        mt = (axis / plx) ** 3 / period**2
        frac = (
            z[8] if free else (mass / mt if mass is not None else 1 - m1 / mt) - f.light
        )
        p = np.array([period, e, phase, frac])
        h = mat[:2]
        v0 = f.matrix(p)[:, 4:] @ np.r_[plx, h.ravel()]
        r = Y[:obs] - v0[:obs]
        if u is not None:
            sky = -frac * (pair(p, u.mjd.values) @ h.T)
            r = np.r_[
                r,
                Y[obs:-4] - np.sum(phi(u) * sky, axis=1) - plx * uh[:, 4],
                np.zeros(4),
            ]
        c = fitx @ (r / err)
        resid = (r - X @ c) / err
        H = (f.y[obs:] - v0[obs:]) / f.err[obs:]
        rv = np.empty(0)
        d = np.empty(0)
        if v is not None:
            vz = -(frac + f.light) * component(v.mjd.values, p, mat[2], plx)
            delta = v.radial_velocity.values - vz
            if rate is not None:
                delta -= rate * v.bend.values
            d = fitv @ (delta / w)
            rv = (delta - B @ d) / w
        total = np.r_[
            resid, H, rv, 1e3 * min(frac - 0.001, 0), 1e3 * max(frac - 0.95, 0)
        ]
        if details:
            b = np.r_[c[:4], plx, h.ravel()]
            return (total @ total, p, b, geometry(p, b, f.light)), dict(
                z=np.r_[z[:8], frac],
                costs=np.array([a @ a for a in (resid[:obs], H, resid[obs:], rv)]),
                hip=c[4:],
                rv=d,
                rvnorm=rv,
            )
        return total

    lo = [3, 0.001, -1, 10, 100, -10, -1.5, -1.5, 0.001]
    hi = [150, 0.92, 1, 50, 1300, 10, 1.5, 1.5, 0.95]
    fit = least_squares(
        calc,
        z0,
        bounds=(lo[: len(z0)], hi[: len(z0)]),
        x_scale="jac",
        max_nfev=1400,
        ftol=1e-10,
    )
    if not fit.success:
        raise ValueError(fit.message)
    return calc(fit.x, True)
