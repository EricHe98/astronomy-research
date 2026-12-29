"""Secondary numerical forecasts fixed after training, before evaluating later visits."""

import numpy as np
from tests import split, arrays
from shape import inverse, direction, runs


def width_forecast(x, pa):
    k = split(x)
    ref = np.percentile(x.mag[k], 10)
    B, D, y, g = arrays(x, pa, ref)
    X = B[:, [0, 2, 3]]
    bases = [X, X * (1 + B[:, [1]]), np.c_[B, D[:, 0]], np.c_[B, D]]
    pred = np.stack(
        [A @ np.linalg.lstsq(A[k], y[k], rcond=None)[0] for A in bases], axis=1
    )
    return pred


def loss(x, pa):
    k = split(x)
    pred = width_forecast(x, pa)
    e = 1e3 * (x.res.to_numpy()[:, None] - pred)
    g = runs(x)
    test = np.stack([(e[g == j] ** 2).mean(0) for j in np.unique(g[~k])])
    return np.sqrt(test.mean(0)), np.sum(test[:, :2] > test[:, [2]], axis=0), len(test)


def motion_forecast(x, angle):
    # Allow the reserved sample to choose its own sky position, proper motion,
    # parallax and color nuisance. Only the variability coefficient is transferred.
    k = split(x)
    ref = np.percentile(x.mag[k], 10)
    r = x[~k].dropna(subset=["al", "cf", "nu", "err", "plx"])
    a = np.deg2rad(r.pa.to_numpy())
    t = (r.mjd.values - r.mjd.mean()) / 365.25
    u = inverse(r, ref)
    sky = np.c_[np.cos(a), np.sin(a)]
    d = 1.76 - 1.61 / np.pi * np.arctan(0.531 * r.color.values) - r.nu.values
    w = 1 / np.hypot(0.2, r.err.values)
    B = np.c_[sky, t[:, None] * sky, r.plx, r.cf.values * d] * w[:, None]
    v = u * np.cos(a - np.deg2rad(angle))
    A = np.c_[r.al.values, v] * w[:, None]
    y, z = (A - B @ (np.linalg.pinv(B) @ A)).T
    coef = (z @ y) / (z @ z)
    g = runs(r)
    sim = (
        2
        * np.random.default_rng(722).integers(2, size=(32768, g[-1] + 1), dtype=np.int8)
        - 1
    ) @ np.bincount(g, z * y)
    return (
        coef,
        int(np.sum(sim >= z @ y - 1e-10)),
        np.array([np.linalg.norm(y - z * amp) for amp in [0, 0.756, coef]]),
    )
