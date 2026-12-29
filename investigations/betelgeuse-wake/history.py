"""Retrospective pooled spectra. Never substitute these for the registered selection."""

import numpy as np
import pandas as pd

from obtain import EPOCH, PERIOD
from ratio import FE, TERMS, compute, data, rebin, reliable, window
from test import assemble, estimate, nightly


def sampling(d, s, shift=1.0, cut=400, small=False, coverage=0.88):
    sel = (d["sample"] == "ori") & reliable(d) & d.id.str.startswith("lwp")
    if small:
        sel &= d.aperture == "SMALL"
    else:
        sel &= (d.aperture == "LARGE") & (d.exposure < cut)
    q = d.loc[sel].reset_index(drop=True)
    _y, _peak, _sn, cv, b, r = compute(s[sel], vel=shift * q.dv.values[:, None, None])
    flux = np.stack([b, r], axis=-1)
    flux[cv < coverage] = np.nan
    return q, flux


def pool(q, f, epoch=EPOCH, period=PERIOD):
    t = (q.mjd.to_numpy() + 2400000.5 - epoch) / period
    win = window(t % 1)
    group = q.assign(cycle=np.floor(t - 0.2).astype(int), window=win).groupby(
        ["cycle", "season", "window"]
    )
    points = []
    for (c, year, k), g in group:
        # Equal dates in a season. Combine calibrated flux before division.
        a = f[g.index]
        days, j = np.unique(g.day, return_inverse=True)
        if len(days) < len(j):
            a = np.stack([mean(a[j == l], 0) for l in range(len(days))])
        b, r = np.nansum(a, axis=0).T
        ratios = np.log(
            np.divide(b, r, where=(b > 0) & (r > 0), out=np.full(len(b), np.nan))
        )
        points.append([c, year, k, len(days), g.mjd.mean(), *ratios])
    return pd.DataFrame(
        points, columns=["cycle", "season", "window", "days", "mjd", *TERMS]
    )


def mean(a, axis):
    n = np.isfinite(a).sum(axis=axis)
    return np.nansum(a, axis=axis) / np.where(n == 0, np.nan, n)


def pooled_stats(g):
    diff = []
    for cycle in [-7, -6]:
        a = g[g.cycle == cycle].groupby("window")[TERMS].mean()
        if -1 not in a.index or 1 not in a.index:
            diff.append(np.full(len(TERMS), np.nan))
        else:
            diff.append((a.loc[1] - a.loc[-1]).to_numpy())
    return np.array(diff)


def rate(g):
    return mean(pooled_stats(g)[:, FE], axis=1)


def summary(g):
    est = rate(g)
    yrs = np.unique(g.loc[(g.window != 0) & (g.cycle.isin([-7, -6])), "season"])
    j = np.stack([rate(g[g.season != yr]) for yr in yrs])
    err = np.std(np.column_stack([j, j.mean(axis=1)]), axis=0) * np.sqrt(len(yrs) - 1)
    return np.r_[est, est.mean()], err


def design(t, p):
    w = 2 * np.pi * (np.asarray(t) + 2400000.5 - EPOCH) / p
    return np.stack([np.cos(w), np.sin(w)], axis=1)


def waveform(d, s):
    st, z = rebin(d, s)
    y = z[:, FE].mean(axis=1)
    h = design(st.mjd, PERIOD)
    b = np.linalg.lstsq(np.c_[h, np.ones(len(h))], y, rcond=None)[0]
    return b[:2]


def regress(
    q, template, period=PERIOD, epoch=EPOCH, trend=False, pulsation=None, steps=False
):
    x = q.mjd.to_numpy()
    a = design(x - (epoch - EPOCH), period) @ template
    cols = [np.ones(len(x))]
    if steps:
        cols.append((q.cycle >= -6).values.astype(float))
    if trend:
        cols.append((x - x.mean()) / 365.25)
    if pulsation:
        cols.extend(design(x, pulsation).T)
    z = np.stack(cols, axis=1)
    np.c_[z, a]
    y = q.value.to_numpy()
    r = y - z @ np.linalg.lstsq(z, y, rcond=None)[0]
    p = a - z @ np.linalg.lstsq(z, a, rcond=None)[0]
    amp = r @ p / (p @ p)
    return np.array(
        [amp, np.sum(r**2), np.sum((r - p) ** 2), np.sum((r - amp * p) ** 2)]
    )


def by_year(q, f):
    g = pool(q, f)
    y = g[[TERMS[j] for j in FE]].mean(axis=1)
    assert np.isfinite(y).all()
    return g.assign(value=y)


def robustness(d, s):
    q, f = sampling(d, s)
    g = by_year(q, f)
    print(
        "short",
        len(q),
        q.day.nunique(),
        g[["cycle", "season", "window", "days", "value"]]
        .round(3)
        .to_string(index=False),
    )
    print("pool contrast", np.round(pooled_stats(g), 3), summary(g))
    q1, f1 = sampling(d, s, small=True)
    print("small", len(q1), pooled_stats(pool(q1, f1)).round(3))
    for k in [0.0, 0.5, 1.0, 1.25]:
        w, v = sampling(d, s, shift=k)
        print("alignment", k, summary(pool(w, v)))
    for k in [2, 3, 4, 6]:
        u = assemble(d, s, sn=k)
        print("individual cuts", k, u.primary.sum(), estimate(nightly(u[u.primary])))
    print("epochs")
    b = waveform(d, s)
    print("predicted cos/sin", b)
    for p in [False, True]:
        for h in [False, True]:
            for period in [None, 420.0, 365.25]:
                kw = {"trend": p, "pulsation": period, "steps": h}
                out = regress(g, b, **kw)
                delete = np.stack(
                    [regress(g[g.season != a], b, **kw) for a in g.season.unique()]
                )
                print(
                    "trend",
                    p,
                    "cycle",
                    h,
                    "pulsation",
                    period,
                    out.round(3),
                    "se",
                    np.std(delete[:, 0]) * np.sqrt(len(delete) - 1),
                )
    vals = []
    wts = []
    for dt in [-124, 0, 124]:
        for per in [2100.0, 2109.0, 2118.0]:
            y = pool(q, f, epoch=EPOCH + dt, period=per)
            vals.append(rate(y))
            wts.append(regress(g, b, epoch=EPOCH + dt, period=per, steps=True)[0])
    print("epoch sensitivity", np.round(vals, 3), np.round(wts, 3))


if __name__ == "__main__":
    robustness(*data())
