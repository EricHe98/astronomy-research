"""Pre-extension predictions for calcium equivalent-width medians."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from archive import roster
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
LOCK = HERE / "predictions.json"
PERIODS = [459, 502, 464, 495]


def encode(x):
    return json.dumps(x, default=lambda v: v.tolist(), allow_nan=False, indent=1) + "\n"


def collapse(a):
    # One outcome per observing night. A repeated reduction cannot
    # beat the best error bar on its own night.
    d = []
    for _, b in a.groupby(np.floor(a.mjd - 0.5)):
        y = b.value.values
        w = 1 / b.sigma.values**2
        d.append(
            [
                np.average(b.mjd, weights=w),
                np.average(y, weights=w),
                max(b.sigma.min(), np.ptp(y) / 2),
                b.group.iloc[0],
            ]
        )
    return pd.DataFrame(d, columns=["mjd", "value", "sigma", "group"])


def published():
    # Numeric measurements transcribed from Manser et al. 2021, Table 2.
    d = pd.read_csv(HERE / "published.csv")
    d["value"] = d[["v1", "v2", "v3"]].mean(axis=1)
    d["sigma"] = np.maximum(
        np.linalg.norm(d[["e1", "e2", "e3"]], axis=1) / 3,
        d[["v1", "v2", "v3"]].std(axis=1) / np.sqrt(3),
    )
    d["group"] = "table"
    return collapse(d)


def season(t):
    return np.floor((np.asarray(t) - 55197) / 365.25).astype(int) + 2010


def kernel(t, s, white=35.0, common=30.0):
    # Additional independent pattern scatter and shared yearly shift.
    g = season(t)
    return np.diag(np.asarray(s) ** 2 + white**2) + (g[:, None] == g) * common**2


def design(t, p, h=1):
    theta = 2 * np.pi * (np.asarray(t) - 58000) / p
    return np.stack(
        [np.ones(len(t))] + [f(j * theta) for j in range(1, h + 1) for f in (np.cos, np.sin)],
        axis=1,
    )


def fit(d, p, h=1, white=35.0, common=30.0, X=None):
    V = kernel(d.mjd, d.sigma, white, common)
    if X is None:
        X = design(d.mjd, p, h)
    y = d.value.values
    Q = X.T @ np.linalg.inv(V)
    cov = np.linalg.inv(Q @ X)
    b = cov @ (Q @ y)
    r = y - X @ b
    return b, cov, r @ np.linalg.solve(V, r), r


def mixture(d, p, t, spread=3.0, white=35.0, common=30.0, h=1):
    # Symmetric weights about each published candidate. At each allowed
    # period, condition the three coefficients on the old data only.
    z = np.linspace(-4, 4, 161)
    prob = np.exp(-z * z / 2)
    prob /= prob.sum()
    mu = []
    cov = []
    for a in p + spread * z:
        b, E, _, _ = fit(d, a, h, white, common)
        X = design(t, a, h)
        mu.append(X @ b)
        cov.append(X @ E @ X.T)
    return prob, np.array(mu), np.array(cov)


def moments(mix):
    prob, mu, cov = mix
    y = prob @ mu
    T = np.tensordot(prob, cov, axes=1) + ((mu - y).T * prob) @ (mu - y)
    return y, np.sqrt(T.diagonal())


def score(mix, d, keep=None, white=35.0, common=30.0):
    # All survey times are correlated via the same coefficients and period.
    if keep is None:
        keep = np.ones(len(d), bool)
    prob, y, cov = mix
    v = d[keep]
    V = kernel(v.mjd, v.sigma, white, common) + cov[:, keep][:, :, keep]
    diff = v.value.to_numpy() - y[:, keep]
    a = np.linalg.solve(V, diff[:, :, None])[:, :, 0]
    chi = (diff * a).sum(axis=1)
    ll = -0.5 * (chi + np.linalg.slogdet(V)[1] + len(v) * np.log(2 * np.pi))
    return 2 * logsumexp(ll + np.log(prob))


def lock():
    d = published()
    dates = {}
    for k in ["bridge", "new", "reserve"]:
        a = roster(k)
        dates[k] = ((a.t_min + a.t_max) / 2).to_list()
    t = np.array(sum(dates.values(), []))
    forecasts = {}
    for p in PERIODS:
        b, E, chi, r = fit(d, p)
        y, s = moments(mixture(d, p, t))
        forecasts[str(p)] = dict(
            coeff=b, old_chi=chi, old_rms=np.sqrt(np.mean(r**2)), residual=r, mu=y, s=s
        )
    return dict(dates=dates, predictions=forecasts)


if __name__ == "__main__":
    out = lock()
    with LOCK.open("x") as f:
        f.write(encode(out))
    for k, i in out["predictions"].items():
        print(k, i["coeff"].round(1), round(i["old_rms"], 1), i["mu"].round(), i["s"].round())
