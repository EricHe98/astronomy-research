"""Blue-to-red diagnostics using published lines with fixed velocity boundaries."""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from obtain import EPOCH, PERIOD
from profiles import TERMS, read

# Absolute velocity limits in km/s about stellar rest.
INNER = np.array([10, 23, 7, 22, 14, 14, 14])
OUTER = np.array([46, 72, 38, 70, 54, 54, 54])


def orient(d):
    q = d.copy()
    t = (q.mjd + 2400000.5 - EPOCH) / PERIOD
    q["phase"] = t % 1
    q["cycle"] = np.floor(t - 0.20).astype(int)
    q["day"] = np.floor(q.mjd).astype(int)
    q["season"] = np.floor((d.mjd - 51544.5) / 365.25 + 0.5).astype(int) + 2000
    q["window"] = window(q.phase)
    return q


def window(phi):
    return np.where(
        (phi >= 0.75) | (phi < 0.15), 1, np.where((phi >= 0.35) & (phi < 0.70), -1, 0)
    )


def compute(s, vel=0.0, blur=0.0, lower=INNER, upper=OUTER, sn=8.0, cov=0.88):
    w, f, e, m = s.transpose(2, 0, 1, 3)
    w = w - vel
    ok = (m == 0) & np.isfinite(f) & (e > 0)
    pixel = np.nanmedian(np.diff(w, axis=2), axis=2)
    half = pixel[:, :, None] / 2
    if blur:
        # STIS sampled at ~4.9 km/s. Across these orders the spacing varies very little.
        blurred = gaussian_filter1d(np.where(ok, f, 0.0), blur / 4.9, axis=-1)
        wt = gaussian_filter1d(ok.astype(float), blur / 4.9, axis=-1)
        f = blurred / np.maximum(wt, 1.0e-9)
        ok &= wt > 0.8
    vals = []
    for sign in [-1, 1]:
        x = w * sign
        g = np.maximum(
            0,
            np.minimum(x + half, upper[:, None]) - np.maximum(x - half, lower[:, None]),
        )
        weight = np.where(ok, g, 0.0)
        total = weight.sum(axis=2)
        mean = weight / np.maximum(total[:, :, None], 1.0e-9)
        flux = (np.where(ok, f, 0.0) * mean).sum(axis=2)
        err = np.linalg.norm(np.where(ok, e, 0.0) * mean, axis=2)
        pk = np.max(
            np.where((x >= lower[:, None]) & (x <= upper[:, None]) & ok, f, -np.inf),
            axis=2,
        )
        vals.append([flux, err, total / (upper - lower), pk])
    (blue, be, cb, pb), (red, re, cr, pr) = vals
    signal = (blue + red) / np.maximum(np.hypot(be, re), 1.0e-15)
    coverage = np.minimum(cb, cr)
    passed = (signal >= sn) & (coverage >= cov)
    diff = (blue - red) / np.maximum(blue + red, 1.0e-15)
    log = 2 * np.arctanh(np.clip(diff, -0.85, 0.85))
    peaks = np.where(
        (pb > 0) & (pr > 0),
        np.log(np.maximum(pb, 1.0e-15) / np.maximum(pr, 1.0e-15)),
        np.nan,
    )
    return np.where(passed, log, np.nan), peaks, signal, coverage, blue, red


def moments(g, y):
    df = pd.DataFrame(y, columns=TERMS)
    df["sign"] = g.window.values
    tab = df.groupby("sign")
    return pd.DataFrame(
        {
            "n_high": tab.count().loc[1],
            "n_low": tab.count().loc[-1],
            "high": np.exp(tab.mean().loc[1]),
            "low": np.exp(tab.mean().loc[-1]),
            "log_diff": tab.mean().loc[1] - tab.mean().loc[-1],
        }
    )


def central(d):
    return (
        (d["sample"] == "hst")
        & (d.offset == 0)
        & (~d.id.isin(["odxg03040", "oen701030", "ofgk05040"]))
    )


FE = [0, 4, 5, 6]


def data(base="spectra"):
    from align import offset

    d, s = read(base)
    with np.load(str(base) + ".npz") as z:
        d["dv"], d["peak"], d["split"] = offset(z["cc"])
    return orient(d), s


def reliable(d):
    return (d.peak >= 0.25) & (d.split < 10) & (d.dv.abs() < 35)


def logs(d, s, velocity=True, **opts):
    pos = d.dv.to_numpy()[:, None, None] if velocity else 0.0
    return compute(s, vel=pos, **opts)[0]


def scans(d, s):
    # Sum the same five pointings on every calibration visit, in a single frame.
    centers = d[central(d)]
    u = np.arange(-110, 111, 2.0)
    rows = []
    for k in centers.id:
        ok = (d.id.str[:6] == k[:6]) & (d.offset.abs() <= 0.05)
        parts = s[ok]
        off = d.loc[ok, "offset"].values
        if len(parts) != 5:
            continue
        assert np.allclose(np.sort(off), np.arange(-2, 3) * 0.025)
        line = []
        for j in range(len(TERMS)):
            block = []
            for (x, y, e, m), shift in zip(parts[:, j], d.dv[ok], strict=True):
                good = (m == 0) & np.isfinite(y) & (e > 0)
                if good.sum() < 10:
                    break
                block.append(np.interp(u, x[good] - shift, y[good]))
            if len(block) != 5:
                break
            line.append(np.sum(block, axis=0))
        if len(line) == len(TERMS):
            rows.append((k, line))
    first = centers.set_index("id").loc[[k for k, _ in rows]].reset_index()
    return first, u, np.array([v for _, v in rows])


def rebin(d, s, extra=10.0):
    a, vel, spec = scans(d, s)
    g = gaussian_filter1d(spec, extra / 2.0, axis=2)
    arr = np.stack(
        [np.broadcast_to(vel, g.shape), g, np.ones_like(g) * 1e-4, np.zeros_like(g)],
        axis=2,
    )
    return a, compute(arr)[0]
