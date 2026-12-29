"""Profile out the out-of-eclipse flux and rotation in each historical season."""

from geometry import EPOCH, P, GAP, shape
import numpy as np
from scipy.optimize import least_squares
import pandas as pd


def seasons(t):
    return np.floor((t + 90) / 365.25).astype(int)


def early(d, rot=True, independent=True):
    t = d.t.to_numpy()
    flux = 10 ** (-0.4 * d.mag.to_numpy())
    err = np.maximum(0.02, d.err.fillna(0.025).to_numpy())
    band = d.band.to_numpy()
    _, b = np.unique(band, return_inverse=True)
    _, g = np.unique(
        np.char.add(band.astype("U1"), seasons(t).astype(str)), return_inverse=True
    )
    A = np.eye(max(g) + 1)[g]
    if rot:
        for spin in [3.293, 14.05]:
            arg = 2 * np.pi * t / spin
            A = np.column_stack(
                [
                    A,
                    np.eye(max(g) + 1)[g] * np.cos(arg)[:, None],
                    np.eye(max(g) + 1)[g] * np.sin(arg)[:, None],
                ]
            )
    X = np.eye(max(b) + 1)[b]
    cycle = np.rint((t - EPOCH) / P)
    h = (t - EPOCH - cycle * P) * 24
    phase = np.arange(2)
    dt = np.array(
        [dict(I=0.083, J=0.136, H=0.146, K=0.136)[k] for k in np.unique(band)]
    )

    def make(z):
        shapes = []
        for j in phase:
            a = z[j] + z[2 + (j if independent else 0)] * cycle / 365
            u = h - a - 24 * j * GAP
            f = np.zeros_like(h)
            for k in range(len(dt)):
                sel = (b == k) & (abs(u) < 9)
                f[sel] = shape(u[sel] / z[-2 + j], j, dt=dt[k])
            shapes.append(-f[:, None] * X)
        return np.column_stack([A, *shapes])

    def solve(z):
        M = make(z) / err[:, None]
        coeff = np.linalg.lstsq(M, flux / err, rcond=None)[0]
        return M @ coeff - flux / err, coeff

    z0 = np.r_[np.zeros(3 + int(independent)), 1, 1]
    ub = np.r_[np.full(2, 2.0), np.full(1 + int(independent), 6.0), 1.3, 1.3]
    lb = -ub.copy()
    lb[-2:] = 0.7
    sol = least_squares(lambda z: solve(z)[0], z0, bounds=(lb, ub), x_scale="jac")
    assert sol.success
    z = sol.x
    return z, solve(z)[1][-2 * X.shape[1] :], sol.fun
