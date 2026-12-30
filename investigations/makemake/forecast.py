"""Predict the held-out positions with both mirror choices and both shape models."""

import numpy as np
from orbit import geometry, search, prediction, refine
from detect import positions


def future(v, cov, g, n=4096, seed=472):
    rng = np.random.default_rng(seed)
    pars = rng.multivariate_normal(v, cov, size=n, method="cholesky")
    # Reuse the same draws across a forecast, retaining correlations.
    z = np.stack([prediction(x, g) for x in pars])
    return z


def sample(d):
    obs = positions(d)
    geo = geometry()
    keys = [k for k in obs if obs[k][0]]
    g = np.array([geo[k] for k in keys])
    xy = np.array([obs[k][1] for k in keys])
    return keys, g, xy


def early(d):
    keys, g, xy = sample(d)
    keep = np.array([not k.startswith("ifmc") for k in keys])
    geo = geometry()
    pending = [k for k in geo if k.startswith(("ifmc", "jw"))]
    reserve = np.array([geo[k] for k in pending])
    solutions = {}
    for ecc in [False, True]:
        fits = search(g[keep], xy[keep], ecc=ecc)
        print("eccentric allowed", ecc, "best outside two leading fits", fits[2][1])
        for i, (v, c, cov) in enumerate(fits[:2]):
            print(
                i,
                "cost",
                round(c, 2),
                "parameters",
                v.round(6),
                "errors",
                np.sqrt(np.diag(cov)).round(5),
            )
            nom = prediction(v, reserve)
            vals = future(v, cov, reserve)
            sig = vals.std(axis=0)
            solutions[ecc, i] = (v, c, cov, nom, sig)
            for k, x, e in zip(pending, nom, sig):
                print(k, *x.round(1), "+-", *e.round(1))
    return solutions


if __name__ == "__main__":
    early(dict(np.load("hst.npz")))
