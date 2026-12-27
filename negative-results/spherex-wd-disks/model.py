"""Predeclared per-window continuum fits and exact, one-disk-per-vote rank tests."""

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from bundle import ROSTER
from spectra import bins, covariance

HOT = np.arange(600, 2201, 20.0)
COOL = np.arange(500, 1001, 25.0)


def planck(w, t):
    # F_nu, normalized at 3 microns.
    w = np.asarray(w)
    return (3 / w) ** 3 * np.expm1(14387.77 / (3 * t)) / np.expm1(14387.77 / (w * t))


def atmosphere(n, s, obj, sp, variant="base"):
    kind = "DB" if str(ROSTER.loc[n, "type"]).startswith(("DB", "DZ", "DC")) else "DA"
    if variant == "switch":
        kind = "DB" if kind == "DA" else "DA"
    grid = np.array(obj["models"][kind])
    temp = grid[:, 0]
    # Observed minus absolute magnitudes. Infer an apparent normalization,
    # allowing the colour temperature to move on the atmosphere sequence.
    star = s["dr3"][0]
    phot = [star["phot_" + k + "_mean_mag"] for k in ["g", "bp", "rp"]]
    cols = [1, 2, 3]
    errors = [0.03, 0.05, 0.05]
    if s["mass"] and variant != "optical":
        m = s["mass"][0]
        for j, k in enumerate(["j", "h"]):
            if m[k + "_m"] and m["ph_qual"][j] in "ABC" and m["cc_flg"][j] == "0":
                phot.append(m[k + "_m"])
                cols.append(4 + j)
                errors.append(max(m[k + "_msigcom"] or 0.1, 0.06 if j == 0 else 0.12))
    base = grid[:, cols] - np.array(phot, dtype=float)
    weights = np.isfinite(base) / np.square(errors)
    base = np.nan_to_num(base)
    anchors = np.array([1.235, 1.662, 2.159, 3.3526, 4.6028])
    flux = np.array([1594, 1024, 666.7, 309.54, 171.787]) * 1e6 * 10 ** (-0.4 * grid[:, 4:9])

    def model(lam):
        x = np.atleast_1d(lam)
        bb = planck(x, temp[:, None])
        adj = np.log(flux / planck(anchors, temp[:, None]))
        return bb * np.exp([np.interp(np.log(x), np.log(anchors), u) for u in adj])

    if variant != "optical":
        for k in [1, 2]:
            a = sp[(sp.det == k) & (sp.wl <= 1.6)]
            if len(a) < 3:
                continue
            pred = model(a.wl.values)
            r = np.median(a.f.values / pred, axis=1)
            if np.min(r) <= 0:
                continue
            sigma = max(
                0.06 if k == 1 else 0.10, np.median(a.stat) / max(1, a.f.median()) / np.sqrt(len(a))
            )
            base = np.column_stack((base, 2.5 * np.log10(r)))
            weights = np.column_stack((weights, np.full(len(r), 1 / sigma**2)))
    # One-sided robust downweighting of near-IR excess at each temperature.
    off = np.average(base[:, :3], weights=weights[:, :3], axis=1)
    suspect = base[:, 3:] - off[:, None] > 0.18
    weights[:, 3:][suspect] = 0
    off = np.average(base, weights=weights, axis=1)
    score = np.sum((base - off[:, None]) ** 2 * weights, axis=1)
    j = np.argmin(score)
    if variant == "catalog":
        j = np.argmin(abs(temp - ROSTER.loc[n, "Teff"]))
    scale = 10 ** (0.4 * off[j])
    return temp[j], lambda w: model(w)[j] * scale


def single(y, inv, Q):
    z = Q @ inv
    denom = np.einsum("ij,ij->i", z, Q)
    amp = np.maximum(0, z @ y) / denom
    scores = y @ inv @ y - amp**2 * denom
    k = np.argmin(scores)
    return int(k), amp[k], scores[k], amp[k] * np.sqrt(denom[k])


def double(y, inv, Q, U):
    a, b = Q @ inv, U @ inv
    v = a @ y
    u = b @ y
    aa = np.sum(a * Q, axis=1)[:, None]
    bb = np.sum(b * U, axis=1)[None, :]
    ab = a @ U.T
    det = aa * bb - ab**2
    h = (v[:, None] * bb - u * ab) / np.maximum(det, 1e-20)
    c = (u * aa - v[:, None] * ab) / np.maximum(det, 1e-20)
    gain = np.where(
        (h >= 0) & (c >= 0) & (HOT[:, None] > COOL) & (det > 0), h * v[:, None] + c * u, -np.inf
    )
    # A lone 500–575 K source lies outside the primary one-T grid. If
    # the best solution is on either one-component face, credit zero gain.
    j, amp, one, _ = single(y, inv, Q)
    cool_only = single(y, inv, U)[2]
    i, k = np.unravel_index(gain.argmax(), gain.shape)
    two = y @ inv @ y - gain[i, k]
    tol = 1e-10 * max(1.0, abs(y @ inv @ y))
    if two >= min(one, cool_only) - tol:
        return one, HOT[j], amp, np.nan, 0.0
    return two, HOT[i], h[i, k], COOL[k], c[i, k]


def shape(g, star, floor, boost=1.0):
    g = g[(g.wl >= 2) & ((g.wl <= 3.5) | (g.wl >= 4))].copy().reset_index(drop=True)
    w = g.wl.values
    short = w <= 3.5
    long = ~short
    if sum(short) < 3 or set(g.det[long]) != {5, 6}:
        return {"gate": "coverage"}
    f = g.f.values
    wd = star(w)
    y = f - wd
    cov = covariance(g, floor, boost) + np.outer(0.05 * wd, 0.05 * wd)
    er = np.sqrt(cov[long][:, long].sum())
    sn = f[long].sum() / er
    Q = planck(w, HOT[:, None])
    U = planck(w, COOL[:, None])
    iv = np.linalg.inv(cov[short][:, short])
    k, a, chi, sig = single(y[short], iv, Q[:, short])
    m = wd + a * Q[k]
    inv = np.linalg.inv(cov)
    chi1 = max(0.0, single(y, inv, Q)[2])
    chi2, hot, ah, cool, ac = double(y, inv, Q, U)
    chi2 = max(0.0, chi2)

    # A held-out mean in each detector, equal weight for the two detectors.
    def resid(p):
        return np.mean([np.mean((f / p - 1)[long & (g.det.values == det)]) for det in [5, 6]])

    result = resid(m)

    # Refit on symmetric cubature perturbations, preserving correlated modes.
    # Include the uncertainty of extrapolating T and scale, even at grid edges.
    def resample(v):
        j, b, _, _ = single(y[short] + v[short], iv, Q[:, short])
        pred = wd + b * Q[j]
        return np.mean([np.mean(((f + v) / pred - 1)[long & (g.det.values == det)]) for det in [5, 6]])

    scatter = np.sqrt(sum((0.5 * (resample(v) - resample(-v))) ** 2 for v in np.linalg.cholesky(cov).T))
    gate = "long S/N" if sn < 5 else "warm S/N" if sig < 3 else "ok"
    return {
        "gate": gate,
        "T": HOT[k],
        "amp": a,
        "snr": sn,
        "warm": sig,
        "R": result,
        "err": scatter,
        "one": chi1,
        "two": chi2,
        "hot": hot,
        "ah": ah,
        "cool": cool,
        "ac": ac,
        "n_short": int(short.sum()),
        "change": max(0, chi1 - chi2),
        "n": len(w),
        "short_chi": chi,
    }


def paired(d, star):
    # Use exactly simultaneous colour information to test time sensitivity.
    # D3 contains hot dust, so gauge it against the short-band model for that
    # visit, never a bare star. Fit one scale per detector pair and visit.
    g = d[d.pair].copy()
    for (v, k), z in g[g.det <= 3].groupby(["v", "det"]):
        short = g[(g.v == v) & g.wl.between(2, 3.5)]
        if len(short) < 3:
            continue
        Q = planck(short.wl.values, HOT[:, None])
        j, a, _, _ = single(
            short.flux.values - star(short.wl.values), np.diag(1 / short.err.values**2), Q
        )
        m = star(z.wl.values) + a * planck(z.wl.values, HOT[j])
        weight = 1 / (z.err.values**2 + (0.05 * m) ** 2)
        scale = (z.flux.values * weight) @ m / ((m * weight) @ m)
        sel = (g.v == v) & g.det.isin([k, k + 3])
        if scale <= 0:
            g = g[~sel]
            continue
        g.loc[sel, ["flux", "err", "wide", "jitter"]] /= scale
    return bins(g)


def ranks(t, col):
    a = t.query('group=="case"')[col].dropna().values
    b = t.query('group=="control"')[col].dropna().values
    n, m = len(a), len(b)
    result = {"cases": n, "controls": m}
    if n < 3 or m < 10:
        return result
    # Dynamic programming counts all labelings, including tied midranks.
    z = (2 * rankdata(np.r_[a, b])).astype(int)
    count = np.zeros((n + 1, 2 * len(z) * n + 1), dtype=np.int64)
    count[0, 0] = 1
    for r in z:
        for i in range(n, 0, -1):
            count[i, r:] += count[i - 1, :-r]
    tail = count[n, z[:n].sum() :].sum()
    den = count[n].sum()
    result.update(
        median_case=np.median(a),
        median_control=np.median(b),
        tail=int(tail),
        total=int(den),
        p=tail / den,
        U=(z[:n].sum() - n * (n + 1)) / 2,
    )
    return result


def evaluate(obj, prepared, variant="base"):
    x, floor, screen, _field, spectra, _hist, _syn, _quiet = prepared
    windows = []
    for n, g in spectra.items():
        t, star = atmosphere(n, obj["stars"][n], obj, g, variant)
        if variant == "paired":
            g = paired(x[n], star)
        for v, w in g.groupby("v"):
            r = shape(w, star, floor, 2 if variant == "double" else 1)
            if not screen.loc[n, "blend_ok"]:
                r["gate"] = "blend"
            windows.append(dict(wd=n, v=v, teff=t, **r))
    scores = pd.DataFrame(windows)
    good = scores[scores.gate == "ok"]
    stars = good.groupby("wd")[["R", "change", "T", "err"]].median().join(ROSTER[["group", "crowded"]])
    stars["visits"] = good.groupby("wd").size()
    return scores, stars


def tests(t):
    a, b = (ranks(t, k) for k in ["R", "change"])
    if "p" in a and "p" in b:
        x, y = sorted([a, b], key=lambda s: s["p"])
        x["Holm"] = min(1, 2 * x["p"])
        y["Holm"] = max(x["Holm"], y["p"])
    return a, b
