"""Retrospective transport of the published RV solution to independent epochs."""

import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from clocks import C
from scipy.optimize import least_squares

from pathlib import Path

HERE = Path(__file__).resolve().parent


def split(rv):
    d = rv[rv.name == "J0852+5142"].copy()
    a = pd.read_csv(C / "sloan.csv")
    a = a[a.id == d.id.iloc[0]]
    w = pd.read_csv(C / "v20.csv")
    w = w[(w.id == d.id.iloc[0]) & w.good].sort_values("t")
    assert len(w) == len(d.query('site=="S"'))
    m = np.abs(a.TAI.to_numpy()[:, None] - w.t.to_numpy()[None, :]) < 5
    assert (m.sum(1) == 1).all() and (m.sum(0) <= 1).all()
    q = d[d.site == "S"].copy()
    ix = q.index[m.argmax(1)]
    d["old"] = d.index.isin(ix)
    d.loc[ix, "original"] = a.RV.to_numpy()
    d.loc[ix, "sigma"] = a.eRV.to_numpy()
    return d


def cov(d, floor=12, extra=10):
    h = np.floor(d.time.to_numpy())
    return np.diag(d.err.to_numpy() ** 2 + extra**2) + floor**2 * (
        h[:, None] == h[None, :]
    )


def basis(d, p, desi=True):
    f = 1440 / p
    ang = 2 * np.pi * f * (d.time.values - 59933)
    h = np.sinc(f * d.s.values / 86400)
    x = np.c_[np.ones(len(d)), h * np.sin(ang), h * np.cos(ang)]
    if desi and (d.site == "D").any():
        x = np.c_[x, d.site.values == "D"]
    if desi and (d.site == "B").any():
        x = np.c_[x, d.site.values == "B"]
    return x


def solve(d, p, floor=12, extra=10):
    L = np.linalg.cholesky(cov(d, floor, extra))
    a = np.linalg.inv(L)

    def fun(p):
        x = a @ basis(d, p)
        y = a @ d.v.values
        c = np.linalg.lstsq(x, y, rcond=None)[0]
        return y - x @ c, c

    df = 0.44 / np.ptp(d.time.values)
    opt = minimize_scalar(
        lambda df: np.sum(fun(1440 / (1440 / p + df))[0] ** 2),
        bounds=(-df, df),
        method="bounded",
        options={"xatol": 1.0e-11},
    )
    period = 1440 / (1440 / p + opt.x)
    r, c = fun(period)

    def residual(u):
        return a @ (d.v.values - basis(d, u[0]) @ u[1:])

    m = least_squares(residual, np.r_[period, c], xtol=1.0e-11)
    return m.x, np.linalg.inv(m.jac.T @ m.jac), sum(m.fun**2)


def broad(d, floor=12, extra=10, high=80, n=24, os=10):
    W = np.linalg.inv(cov(d, floor, extra))
    X = basis(d, 2500)[:, [0] + list(range(3, basis(d, 2500).shape[1]))]
    W -= W @ X @ np.linalg.inv(X.T @ W @ X) @ X.T @ W
    t = d.time.values - 59933
    v = d.v.to_numpy()
    s = d.s.to_numpy() / 86400
    grid = np.arange(0.03, high, 1 / (os * np.ptp(t)))

    def score(f):
        a = np.multiply.outer(f, 2 * np.pi * t)
        h = np.sinc(np.multiply.outer(f, s))
        x = h * np.cos(a)
        y = h * np.sin(a)
        b = x @ W
        c = y @ W
        xx = (b * x).sum(1)
        yy = (c * y).sum(1)
        xy = (b * y).sum(1)
        u = b @ v
        z = c @ v
        return (u * u * yy + z * z * xx - 2 * xy * u * z) / np.maximum(
            1e-30, xx * yy - xy * xy
        )

    pow = np.concatenate([score(grid[i : i + 8192]) for i in range(0, len(grid), 8192)])
    k = np.flatnonzero(
        (pow >= np.r_[-np.inf, pow[:-1]]) & (pow >= np.r_[pow[1:], -np.inf])
    )
    return sorted(
        [solve(d, 1440 / grid[j], floor, extra) for j in k[np.argsort(-pow[k])[:n]]],
        key=lambda z: z[-1],
    )


def amp(x):
    return np.hypot(x[2], x[3])


def delta(x, d):
    w = 1 / (d.err.values**2 + 100)
    k = np.floor(d.time.values) == np.floor(d.time.min())
    a = np.atleast_2d(x)
    f = 1440 / a[:, 0, None]
    ang = 2 * np.pi * f * (d.time.values - 59933)
    v = a[:, 1, None] + (
        a[:, 2, None] * np.sin(ang) + a[:, 3, None] * np.cos(ang)
    ) * np.sinc(f * d.s.values / 86400)
    return np.average(v[:, ~k], axis=1, weights=w[~k]) - np.average(
        v[:, k], axis=1, weights=w[k]
    )


def swing(d):
    k = np.floor(d.time.values) == np.floor(d.time.min())
    w = 1 / (d.err.values**2 + 100)
    g = np.where(k, -w / w[k].sum(), w / w[~k].sum())
    return g @ d.v, np.sqrt(g @ cov(d) @ g)
