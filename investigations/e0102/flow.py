"""Models in mas/yr. A rate of 1 per kyr times 1 arcsec gives 1 mas/yr."""

import numpy as np
import pandas as pd

from track import info, measure, motion

T1 = (56392.06 - 52927.89) / 365.25
T2 = (60914.90 - 56392.06) / 365.25
TP = (56790.1 - 49902.3) / 365.25
# west, north arcsec offsets relative to Banovetz et al. Table 2
COS = 15 * np.cos(np.deg2rad(72 + 113.92 / 3600))
SITES = {
    "Banovetz": (0.0, 0.0),
    "Finkelstein": (0.43 * COS, -0.98),
    "X-forward": (0.516 * COS, 0.45),
    "X-reverse": (0.432 * COS, 1.17),
    "compact": (-0.22 * COS, -6.28),
}


def table(p, a, b, dt, offset=None, **kw):
    z = measure(a, b, offset, **kw)
    d = motion(pd.concat([info(p), z], axis=1), dt)
    d["u"] = 50 * d.dx / dt
    d["v"] = 50 * d.dy / dt
    return d


def quality(d, rho=0.93):
    return (
        (d.rho >= rho)
        & (d[["dx", "dy"]].abs().max(axis=1) < 4.8)
        & (d.s1 / d.s0).between(0.50, 2.0)
    )


def vec(d):
    return d[["u", "v"]].values


def loc(d):
    return d[["x", "y"]].values * 0.05


def weights(d):
    return 1.0 / d.groupby("sector").x.transform("size").values


def fit(d, site=None, two=False):
    # Equal total weight per 20 degree sector, Huber on the two-vector length.
    x = loc(d)
    if site is not None:
        x = x - np.array(site)
    z = [x.ravel()]
    if two:
        z.append((x * d.slow.values[:, None]).ravel())
    if site is None:
        z.extend(np.tile(np.eye(2), (len(x), 1)).T)
    A = np.stack(z, axis=1)
    v = vec(d).ravel()
    base = weights(d)
    w = base
    for _ in range(14):
        B = A.T * np.repeat(w, 2)
        beta = np.linalg.solve(B @ A, B @ v)
        dev = np.linalg.norm((A @ beta - v).reshape(-1, 2), axis=1)
        w = base / np.maximum(1, dev / 1.25)
    if site is not None:
        beta = np.r_[beta, -beta[0] * np.asarray(site)]
    return np.insert(beta, 1, 0.0) if not two else beta


def center(b):
    return -b[2:] / b[0]


def pred(d, b):
    return loc(d) * (b[0] + b[1] * d.slow.values[:, None]) + b[2:]


def loss(d, b):
    z = np.linalg.norm(vec(d) - pred(d, b), axis=1)
    return np.where(z < 1.25, z * z, 2.50 * z - 1.25**2)


def ratecontrast(d):
    fast = d[~d.slow].groupby("sector").rate.median().mean()
    slow = d[d.slow].groupby("sector").rate.median().mean()
    return fast - slow


def summarize(d):
    b = fit(d)
    return np.r_[b[0], center(b), ratecontrast(d), -fit(d, two=True)[1]]


def jk(d, fun=summarize):
    stats = []
    for size in [20, 45]:
        k = d.pa // size
        vals = np.stack([fun(d[k != i]) for i in np.unique(k)])
        stats.append(vals.std(axis=0) * np.sqrt(len(vals) - 1))
    return fun(d), np.maximum(*stats)


def examine(d, lab):
    stat, se = jk(d)
    v = fit(d)
    print(
        lab,
        len(d),
        d.sector.nunique(),
        "rate, pole, sector contrast, intercept-adjusted contrast",
        stat.round(4),
        "jk",
        se.round(4),
        "age",
        round(1000 / v[0]),
        "median speed",
        round(d.speed.median(), 3),
    )
    return stat, se


def forecasts(d):
    out = {"single": fit(d, (0, 0)), "two": fit(d, (0, 0), True), "free": fit(d)}
    out.update(
        {f"scale{t}": np.array([1000 / t, 0.0, 0.0, 0.0]) for t in [1738, 1948, 2600]}
    )
    return out


def compare(d, models):
    means = {}
    for name, b in models.items():
        v = loss(d, b)
        sector = pd.Series(v, index=d.index).groupby(d.sector).mean()
        means[name] = sector
    return pd.DataFrame(means)
