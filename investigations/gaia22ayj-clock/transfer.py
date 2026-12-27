"""Pulse transfer to the IR. Only the ZTF fits set the template."""

import numpy as np
from model import BASE, basis
from pulses import FORECAST, ledger, score, stats


def optical(z, key="reported"):
    x, q = FORECAST["grid"][key][0][:2]
    from model import Fit

    a = z[z.filtercode == "zr"]
    X = Fit(a).design(x, q)
    y = 10 ** ((23.9 - a.mag.to_numpy()) / 2.5)
    fits = []
    for j in [None, *sorted(a.season.unique())]:
        u = a.season.to_numpy() != j
        fits.append(np.linalg.lstsq(X[u], y[u], rcond=None)[0][1:])
    return np.array(fits)


def transfer(args, c):
    g, b, v, n = args
    a = np.einsum("i,vij,j->v", c, g, c)
    z = np.einsum("vi...,i->...v", b, c)
    num = np.sum(z, axis=-1)
    den = a.sum()
    alpha = num / den
    if den <= 1.0e-12:
        raise ValueError("no within-visit template power")
    jk = np.nan
    if np.all(den - a > den * 1.0e-8):
        jk = ((np.expand_dims(num, -1) - z) / (den - a)).std(axis=-1) * np.sqrt(len(v) - 1)
    return {
        "n": n,
        "nvisit": len(v),
        "alpha": alpha,
        "jack": jk,
        "formal": den**-0.5,
        "gain_half": num - 0.25 * den,
        "gain_unit": 2 * num - den,
    }


def injection(d, k, c):
    # Synthetic grid, true phase on nominal ephemeris. Independent circular PSF.
    from model import clock

    x, q = FORECAST["grid"]["reported"][0][:2]
    T = basis(clock(d.t.to_numpy(), x, q), 7.7, BASE + x * 0.001)[:, 1:] @ c
    args = stats(d, k, injected=(T * d[k + "_transfer"].to_numpy())[:, None])
    return transfer(args, c)["alpha"][0] - transfer(stats(d, k), c)["alpha"]


def projection(d, c, k="ayj", key="reported", saa=0):
    a = stats(d, k, key, saa)
    v = transfer(a, c[0])
    rates = [transfer(a, coef)["alpha"] for coef in c[1:]]
    v["optical"] = np.std(rates) * np.sqrt(len(rates) - 1)
    order = np.arange(1000) / 1000
    phase = np.array([1, 1, 2, 2]) * 2 * np.pi * order[:, None]
    b = c[0]
    rot = b * np.cos(phase) + b[[1, 0, 3, 2]] * np.sin(phase) * [1, -1, 1, -1]
    rhs = rot @ a[1].sum(axis=0)
    den = np.einsum("ji,ji->j", rot @ a[0].sum(axis=0), rot)
    v.update(best_unit_gain=(2 * rhs - den).max(), max_alpha=(rhs / den).max())
    return v


def checks(d, z):
    c = optical(z)
    print("primary", projection(d, c))
    for k in ["steady", "free"]:
        print(k, projection(d, optical(z, k), key=k))
    for group, sub in [
        ("2014-17", d[d.t < 58119]),
        ("2022-24", d[d.t >= 59580]),
        *list(d.groupby("sign")),
    ]:
        if len(sub) < 10:
            continue
        print(group, transfer(stats(sub, "ayj"), c[0]))
    for k, limit in [("fixed", 0), ("ayj", 5), ("ayj", -100)]:
        print(k, limit, transfer(stats(d, k, saa=limit), c[0]))
    for family in ("ring", "J"):
        keys = [
            k
            for k in d
            if k.startswith(family) and "_" not in k and (d[k].notna() & (d.saa > 0)).sum() >= 40
        ]
        w = np.array([transfer(stats(d, k), c[0])["alpha"] for k in keys])
        print(
            family,
            len(w),
            np.round([w.min(), w.max(), w.mean(), w.std(ddof=1), np.sqrt(np.mean(w * w))], 4),
        )
        if family == "ring":
            print("injection response", np.round([injection(d, k, c[0]) for k in keys], 4))
    print("target response", injection(d, "ayj", c[0]))


if __name__ == "__main__":
    import sys

    from calibrate import photometry
    from model import setup
    from obtain import TARGET

    z = setup(photometry(*next(iter(TARGET.items()))))
    z = z[~z.event]
    for band in [1, 2] if "--w2" in sys.argv else [1]:
        d = ledger(band, signal=True)
        a = score(stats(d, "ayj"))
        print("trained", band, a)
        if "--reserve" in sys.argv:
            d = ledger(band, True, True)
            print("fixed", score(stats(d, "ayj"), a["coef"]))
            print("free", score(stats(d, "ayj")))
        checks(d, z)
