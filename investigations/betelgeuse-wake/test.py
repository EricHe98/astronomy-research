"""Frozen test on a fixed ephemeris, two long-wave prime cycles, one contrast."""

from itertools import product

import numpy as np

from obtain import EPOCH, PERIOD
from ratio import FE, TERMS, data, logs, rebin, reliable, window


def assemble(d, s, cols=FE, need=2, velocity=True, **kw):
    _a, z = rebin(d, s)
    y = logs(d, s, velocity=velocity, **kw)
    # Flat offset from HST per line, independent of the IUE time series.
    grid = y[:, cols] - z.mean(axis=0)[cols]
    n = np.isfinite(grid).sum(axis=1)
    x = np.nansum(grid, axis=1) / np.maximum(n, 1)
    m = d.copy()
    m[TERMS] = y
    m["n"] = n
    m["value"] = np.where(n >= need, x, np.nan)
    m["good"] = reliable(d) & (n >= need)
    m["primary"] = (
        (m["sample"] == "ori")
        & m.id.str.startswith("lwp")
        & (m.aperture == "LARGE")
        & m.good
    )
    return m


def nightly(m):
    q = m.groupby("day").agg({"value": "mean", "mjd": "mean", "season": "first"})
    return q.reset_index()


def coeff(q, epoch=EPOCH, period=PERIOD):
    t = (q.mjd.values + 2400000.5 - epoch) / period
    bins = window(t % 1)
    cyc = np.floor(t - 0.2).astype(int)
    season = q.season.values
    weights = []
    for orbit in [-7, -6]:
        a = np.zeros(len(q))
        for sign in [-1, 1]:
            use = (cyc == orbit) & (bins == sign)
            if not np.any(use):
                return None
            _, j, n = np.unique(season[use], return_inverse=True, return_counts=True)
            a[use] = sign / len(n) / n[j]
        weights.append(a)
    return np.array(weights)


def estimate(q):
    w = coeff(q)
    if w is None:
        return None
    y = q.value.values
    seasons = q.season.values
    part = w @ y
    z = w.mean(axis=0)
    use = np.unique(seasons[z != 0])
    delete = []
    for yr in use:
        a = q[q.season != yr]
        b = coeff(a)
        delete.append(np.nan if b is None else np.mean(b @ a.value.values))
    se = np.std(delete) * np.sqrt(len(delete) - 1)
    # Conditional empirical null. Collapse the measurements within year before
    # flipping residual signs, keeping the sampling and both cycle labels intact.
    resid = y - np.average(y, weights=abs(z))
    pieces = np.array([np.dot(z[seasons == yr], resid[seasons == yr]) for yr in use])
    flips = np.array(list(product([-1.0, 1.0], repeat=len(use)))) @ pieces
    error = np.max([se, abs(part[0] - part[1]) * 0.5, 0.07])
    return {
        "cycles": part,
        "contrast": part.mean(),
        "jk": se,
        "error": error,
        "extreme": int((flips >= part.mean() - 1e-10).sum()),
        "total": len(flips),
        "years": use,
    }


def results(d, s):
    m = assemble(d, s)
    for k in ["ori", "tau", "gcru", "older"]:
        sel = m[m["sample"] == k]
        print(
            k,
            len(sel),
            sel.good.sum(),
            sel.groupby(["aperture", "good"]).size().to_dict(),
        )
    q = nightly(m[m.primary])
    print("forecast", m.primary.sum(), len(q), estimate(q))
    u = (
        m.loc[m.primary]
        .groupby(["season", "cycle", "window"])
        .value.agg(["size", "mean", "std"])
    )
    print(u.round(3).to_string())
    print(
        "bridge",
        m.loc[
            (m["sample"] == "older") & (m.offset == 0),
            ["id", "comment", "phase", "value", "dv", "n"],
        ].round(3),
    )
    return m


if __name__ == "__main__":
    results(*data())
