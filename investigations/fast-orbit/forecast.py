"""Prediction costs with local spin changes profiled, without fitting the validation clock."""

import numpy as np
from velocity import GBM


def clocks(v):
    return np.array([v.fit(GBM, r)[0] for r in [None, -1.98, -3.7, 0]] + [list(GBM)])


def scores(v, p):
    return np.stack([np.bincount(v.idx, v.resid(q) ** 2) for q in p])


def shifted(v, p):
    from scipy.optimize import minimize_scalar

    def loss(h):
        orb = p.copy()
        orb[0] += h
        return np.sum(v.resid(orb) ** 2)

    r = minimize_scalar(loss, bounds=(-5, 5), method="bounded")
    return r.x, loss(0) - r.fun
