"""Photometric calibration and binned spectra. Units are vacuum µm, µJy, UTC MJD."""

import numpy as np
import pandas as pd

from bundle import ROSTER, expand
from calibrate import calibration, data, robust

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


def wise(info):
    w = expand(info["history"])
    if w.empty:
        return pd.DataFrame()
    for k in ["1", "2"]:
        if "n" + k not in w:
            w["n" + k] = 0
        w.loc[w["n" + k].fillna(0) < 6, ["f" + k, "e" + k]] = np.nan
    return w.sort_values("mjd").reset_index(drop=True)


def baseline(w, k):
    if w.empty:
        return None
    g = w.dropna(subset=["f" + k, "e" + k])
    if len(g) < 6:
        return None
    f = g["f" + k].values
    last = g[g.mjd >= g.mjd.max() - 365.25]
    return {
        "med": np.median(f),
        "rms": robust(f),
        "n": len(f),
        "last": last["f" + k].median(),
        "last_err": max(last["e" + k].median(), robust(last["f" + k])),
        "peak": f.max(),
        "peak_err": g.loc[g["f" + k].idxmax(), "e" + k],
        "start": g.mjd.min(),
        "stop": g.mjd.max(),
    }


def prepare(obj):
    # This is the only place the empirical scatter is selected. No test scores enter.
    x = {n: data(s) for n, s in obj["stars"].items()}
    floor, screen, field = calibration(x)
    from calibrate import blanks

    # Freeze the blend gate on the full comparison ensemble. For subsequent
    # inference use the larger scatter from stars never used for registration.
    for k, y in field[field.ref >= 2].groupby("det"):
        if len(y) >= 3:
            floor[k] = max(floor[k], robust(y.delta))
    inflate = max(1.0, robust(blanks(x)))
    for d in x.values():
        d.loc[d.det > 3, "err"] *= inflate
    clean = []
    hist = {}
    spectra = {}
    synthetic = []
    for n, d in x.items():
        s = obj["stars"][n]
        w = wise(s)
        hist[n] = [baseline(w, k) for k in ["1", "2"]]
        if (
            ROSTER.loc[n, "group"] == "control"
            and screen.loc[n, "blend_ok"]
            and not ROSTER.loc[n, "crowded"]
        ) and all(h and h["med"] > 0 for h in hist[n]):
            clean.append((max(h["rms"] / h["med"] for h in hist[n]), n))
        # Cross-talk is correlated across a window. Take the larger
        # pointing/neighbor allowance before constructing its covariance.
        d.loc[:, "jitter"] = np.maximum(d.jitter, d.leak_flux)
        g = spectra[n] = bins(d)
        for v, win in g.groupby("v"):
            for k in [1, 2]:
                r = convolve(win, obj["response"][k - 1], floor, k)
                if r:
                    synthetic.append([n, v, k, *r])
    syn = pd.DataFrame(
        synthetic, columns=["wd", "v", "band", "mjd", "lo", "hi", "raw", "err", "cover", "edge", "tail"]
    )
    quiet = [n for _, n in sorted(clean)[: len(clean) // 2]]
    return x, floor, screen, field, spectra, hist, syn, quiet


def transfer(syn, hist, quiet, exclude, k):
    # Photometric transfer uses one median per quiet historical control.
    diffs = []
    for n in quiet:
        if n == exclude:
            continue
        f = syn[(syn.wd == n) & (syn.band == k)].raw.median()
        b = hist[n][k - 1]
        if np.isfinite(f) and b and b["med"] > 0:
            diffs.append(f / b["med"])
    if len(diffs) < 5:
        return np.nan, np.nan, len(diffs)
    return np.median(diffs), robust(diffs), len(diffs)


def audit(obj, prepared):
    x, _floor, screen, _field, _spectra, hist, syn, quiet = prepared
    print("Quiet controls", len(quiet), quiet)
    print("Coverage", syn.groupby("band").wd.nunique().to_dict())
    for k in [1, 2]:
        print("W", k, "transfer and scatter", transfer(syn, hist, quiet, None, k))
    print("Unresolved", screen.index[~screen.blend_ok].tolist())
    print("Median overlapping DR1 re-extraction ratios by detector")
    rows = []
    for n, s in obj["stars"].items():
        p = expand(s["published_bins"])
        if len(p) == 0:
            continue
        d = x[n].query("release=='dr1'")
        for k, g in d.groupby("det"):
            f = np.interp(g.wl, p.effective_wavelength_um, p.flux_mJy * 1e3)
            if np.median(f) > 0 and np.median(g.flux) > 3 * np.median(g.err):
                rows.append([n, k, g.flux.median() / np.median(f)])
    print(
        pd.DataFrame(rows, columns=["wd", "det", "ratio"])
        .groupby("det")
        .ratio.agg(["size", "median", robust])
    )
    return rows
