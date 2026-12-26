"""Pilot quality and synthetic band dates. No temperature fit after gate failure."""

import numpy as np
import pandas as pd


def visits(t):
    out = np.zeros(len(t), int)
    if len(t):
        start = t[0]
        for i, x in enumerate(t[1:], 1):
            if x - start > 45:
                start = x
                out[i:] += 1
    return out


# One bin never crosses a detector boundary.
LIMITS = [
    (0.735, 1.125, 8),
    (1.09, 1.66, 8),
    (1.63, 2.43, 8),
    (2.41, 3.84, 12),
    (3.79, 4.43, 6),
    (4.40, 5.02, 6),
]


def bins(d):
    rows = []
    d = d.copy()
    d["channel"] = -1
    for k, (lo, hi, count) in enumerate(LIMITS, 1):
        cent = np.linspace(lo, hi, count + 1)[1:-1]
        sel = d.det == k
        d.loc[sel, "channel"] = np.searchsorted(cent, d.wl[sel])
    for (v, k, c), g in d.groupby(["v", "det", "channel"]):
        w = 1 / np.maximum(g.err, 0.5 * g.err.median()) ** 2
        w = w / w.sum()
        f = g.flux @ w
        # Intra-window scatter is clustered by UTC day. A detector-wide
        # calibration term is added through the covariance below.
        days = g.mjd.astype(int)
        day = (g.flux * w).groupby(days).sum() / w.groupby(days).sum()
        std = day.std() / np.sqrt(len(day)) if len(day) > 1 else 0
        err = max(np.linalg.norm(w * g.err), std)
        rows.append(
            (
                v,
                k,
                c,
                len(g),
                w @ g.mjd,
                g.start.min(),
                g.end.max(),
                w @ g.wl,
                f,
                err,
                abs(w @ g.wide - f),
                w @ g.jitter,
                g.pair.sum(),
            )
        )
    return pd.DataFrame(
        rows,
        columns=[
            "v",
            "det",
            "c",
            "count",
            "mjd",
            "lo",
            "hi",
            "wl",
            "f",
            "stat",
            "wide",
            "jitter",
            "pairs",
        ],
    )


def covariance(g, floor, boost=1.0):
    m = np.diag(g.stat.values**2)
    for k in g.det.unique():
        t = (g.det == k).values
        amp = np.maximum(abs(g.f.values), g.stat.values)
        for a in [floor[k] * amp, g.wide.values, g.jitter.values]:
            m += np.outer(t * a, t * a) * boost**2
    return m


def convolve(g, rsr, floor, b):
    lam, tr = np.array(rsr).T
    resp = tr / lam * np.gradient(lam)
    pivot = [3.3526, 4.6028][b - 1]
    w = resp / np.sum(resp * (pivot / lam) ** 2)  # Rayleigh-Jeans Vega proxy
    g = g.sort_values("wl")
    x = g.wl.values
    if b == 1 and sum(g.det == 4) < 4:
        return None
    if b == 2 and (sum(g.det == 5) < 2 or sum(g.det == 6) < 2):
        return None
    inside = (lam >= 0.75) & (lam <= 5)
    near = abs(lam[:, None] - x).min(axis=1) < 0.18
    cover = resp[near & inside].sum() / resp[inside].sum()
    if cover < 0.8:
        return None
    mat = np.array([np.interp(lam, x, t) for t in np.eye(len(x))]).T
    coeff = w @ mat
    f = coeff @ g.f
    tail = lam / np.clip(lam, x.min(), x.max())
    i = mat @ g.f.values
    # Enlarge the extrapolation budget through a 500 K Wien slope as well.
    change = max(abs(w @ (i * (tail**k - 1))) for k in [-2, 2, 4])
    e = np.sqrt(coeff @ covariance(g, floor) @ coeff + change**2)
    # The flux is a linear combination of exposure measurements. Carry the
    # identical weights into the date, including the nonzero response wings.
    support = g[coeff > 0]
    assert (coeff >= 0).all() and len(support)
    return (
        float(coeff @ g.mjd / coeff.sum()),
        support.lo.min(),
        support.hi.max(),
        float(f),
        float(e),
        float(cover),
        float(change),
        float(resp[lam > 5].sum() / resp.sum()),
    )


def phot(d):
    # Sort accepted times using all epochs to assign the 45-day windows.
    d = d.sort_values("mjd").copy()
    d["v"] = visits(d.mjd.values)
    t = d[d.status == "ok"].copy()
    if t.empty:
        return t
    t["pair"] = t.id.str.replace(r"D[1-6]_spx.*", "", regex=True).duplicated(keep=False)
    t["jitter"] = np.maximum(t.jitter, t.leak_flux)
    return t


def summary(d):
    q = phot(d)
    red = q[q.det >= 4]
    saturated = (d.status == "saturated").any()
    ok = (
        not saturated and (q.det <= 3).any() and not red.empty and red.flux.median() > 0
    )
    out = dict(
        total=len(d),
        saturation=int((d.status == "saturated").sum()),
        usable=len(q),
        overflow=int((d.overflow > 0).sum()),
        bloom=int((d.bloom > 0).sum()),
        finast=int((d.finast != 0).sum()),
        edge=int(((d.status == "edge") | (d.truncated == 1)).sum()),
        fullsample=int((d.fullsample > 0).sum()),
        passes=bool(ok),
    )
    if not red.empty:
        scale = abs(red.flux).median()
        out.update(
            corr=red["corr"].max(),
            leak=red.leak_flux.median() / scale,
            psf=abs(red.wide - red.flux).median() / scale,
            nclose=int(red.nclose.max()),
        )
    return out


def synthetic(g, rsr, floor):
    rows = []
    for v, s in g.groupby("v"):
        for k in [1, 2]:
            r = convolve(s, rsr[k - 1], floor, k)
            if r:
                mjd, lo, hi, flux, err, cover, edge, tail = r
                rows.append(
                    dict(
                        v=int(v),
                        band=k,
                        mjd=mjd,
                        lo=lo,
                        hi=hi,
                        flux=flux,
                        error=err,
                        coverage=cover,
                        edge=edge,
                        tail=tail,
                    )
                )
    return rows


def response():
    from archive import C, get

    out = []
    for i in [1, 2]:
        p = get(
            C / f"w{i}.txt",
            f"https://wise2.ipac.caltech.edu/docs/release/allsky/expsup/figures/RSR-W{i}.txt",
        )
        out.append(np.loadtxt(p)[:, :2].tolist())
    return out


def pilot():
    from archive import C, priority

    r = response()
    count = 0
    clean = 0
    for n in priority + ["P113", "P024", "P014", "P018"]:
        d = pd.read_csv(C / n / "fits.csv")
        s = summary(d)
        print(n, s)
        if s["passes"]:
            t = synthetic(bins(phot(d)), r, {k: 0.05 for k in range(1, 7)})
            print(
                pd.DataFrame(t)[["band", "mjd", "lo", "hi", "flux"]]
                .round(2)
                .to_string(index=False)
            )
            count += 1
            clean += int(s["corr"] < 0.8 and max(s["leak"], s["psf"]) < 0.1)
    return count >= 2 and clean >= 1


if __name__ == "__main__":
    print("Go:", pilot())
