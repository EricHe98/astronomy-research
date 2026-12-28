"""Fit and freeze the training results. No Pan-STARRS data used by this file."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from clocks import FAMILIES, P0, Clock, modes, phase
from scipy.special import ndtri
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent


def pulse(a, f, years):
    # Equal g/r template average. Differentiate the fitted amplitudes through
    # the timing solution. Also retain uncertainty at fixed timing.
    v = f["v"]
    X = a.design(v, years) / a.s[:, None]
    L = np.zeros((3, X.shape[1]))
    for j, tag in enumerate(("1c", "1s", "2c")):
        for b in ("zg", "zr"):
            L[j, a.labels.index(b + tag)] = 0.5

    def coefficients(u):
        return L @ a.model(u, years)[1]

    step = np.array([0.003, 0.00002, 0.0003, 0.003, 0.003, 0.001])
    D = np.stack(
        [
            (coefficients(v + s) - coefficients(v - s)) / (2 * h)
            for s, h in zip(np.diag(step), step)
        ],
        axis=1,
    )
    noise = L @ np.linalg.inv(X.T @ X) @ L.T * max(1, f["chi"] / f["dof"])
    R = np.vstack([np.eye(len(v)), D])
    cov = R @ f["formal"] @ R.T
    cov[-3:, -3:] += noise
    delete = []
    for k, x in f["drop"].items():
        z = Clock(a.d[a.season != k])
        cf = dict(zip(z.labels, z.model(x, years)[1]))
        delete.append(np.r_[x, [(cf["zg" + j] + cf["zr" + j]) / 2 for j in ("1c", "1s", "2c")]])
    # Include the full seasonal jackknife in addition to the formal error.
    jk = np.cov(np.array(delete).T, ddof=0) * (len(delete) - 1)
    return dict(mu=np.r_[v, coefficients(v)], cov=cov + jk, formal=cov, jack=jk, years=years)


def draws(item, m=13, seed=725, lag=10.0):
    mu = np.array(item["mu"])
    cov = np.array(item["cov"])
    # Use fixed units before diagonalizing the mixed covariance.
    scale = np.sqrt(np.maximum(1.0e-16, np.diag(cov)))
    w, U = np.linalg.eigh(cov / np.outer(scale, scale))
    assert min(w) > -1.0e-5
    raw = ndtri(qmc.Sobol(len(mu) + 1, scramble=True, seed=seed).random_base2(m))
    out = mu + scale * ((raw[:, :-1] * np.sqrt(np.maximum(0, w))) @ U.T)
    out[:, 0] += lag * raw[:, -1]
    return out


def predict(t, dt, item, m=13, seed=725, lag=10.0):
    v = draws(item, m, seed, lag)
    ph = phase(t, v[:, None, :], item["years"])
    z = np.exp(2j * np.pi * ph)
    mag = (z.real * v[:, 6, None] + z.imag * v[:, 7, None]) * np.sinc(dt / P0)
    mag += (z * z).real * v[:, 8, None] * np.sinc(2 * dt / P0)
    return 10 ** (-0.4 * mag) - 1


def freeze(d):
    a = Clock(d)
    result = modes(d)
    out = {}
    for k, (rate, years) in FAMILIES.items():
        f = a.assess(rate, years, result[0]["v"])
        assert all(f["coef"][tag + "2c"] > 0 for tag in a.band)
        out[k] = dict(chi=f["chi"], dof=f["dof"], **pulse(a, f, years))
    return out


def encode(d):
    return json.dumps(d, default=lambda x: x.tolist(), allow_nan=False, indent=1) + "\n"


if __name__ == "__main__":
    from obtain import C

    a = pd.read_csv(C / "train.csv").query("clean")
    v = freeze(a)
    dest = HERE / "predictions.json"
    with dest.open("x") as f:
        f.write(encode(v))
    t = np.array([55400.0, 55800.0, 56200.0, 56600.0, 57000.0])
    for k, p in v.items():
        print(k, p["chi"], p["mu"], np.sqrt(p["cov"].diagonal()))
        print(
            "predicted seconds later than quadratic",
            ((phase(t, v["quadratic"]["mu"]) - phase(t, p["mu"], p["years"])) * P0).round(2),
        )
