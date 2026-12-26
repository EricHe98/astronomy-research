"""WISE brightness thresholds and SPHEREx endpoint comparisons."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import norm

from bundle import ROSTER
from model import atmosphere
from spectra import covariance, transfer


def changes(obj, prepared):
    _x, _floor, screen, _field, _spectra, hist, syn, quiet = prepared
    records = []
    for r in syn.itertuples():
        n = r.wd
        b = hist[n][r.band - 1]
        if not b:
            continue
        cal, spread, count = transfer(syn, hist, quiet, n, r.band)
        if not np.isfinite(cal) or cal <= 0:
            continue
        # Use the scatter of whole control disks. It includes intrinsic
        # variability, chromatic mismatch and the mission-to-mission offset.
        f = r.raw / cal
        err = np.hypot(r.err / cal, spread / cal * max(abs(f), b["med"]))
        a = (f - b["last"]) / np.hypot(err, max(b["last_err"], b["rms"]))
        c = (f - b["peak"]) / np.hypot(err, max(b["peak_err"], b["rms"]))
        clean = bool(screen.loc[n, "blend_ok"] and not ROSTER.loc[n, "crowded"])
        # Local 3-sigma requirement at measured errors. Re-evaluating the
        # fractional scatter for a brighter source can raise this threshold.
        records.append(
            dict(
                wd=n,
                v=r.v,
                band=r.band,
                mjd=r.mjd,
                lo=r.lo,
                hi=r.hi,
                threshold_ratio=max(
                    b["last"] + 3 * np.hypot(err, max(b["last_err"], b["rms"])),
                    b["peak"] + 3 * np.hypot(err, max(b["peak_err"], b["rms"])),
                )
                / b["med"]
                if b["med"] > 0
                else np.nan,
                flux=f,
                err=err,
                scale=cal,
                scatter=spread,
                ncal=count,
                clean=clean,
                zlast=a,
                zmax=c,
                z=min(a, c),
                **b,
            )
        )
    z = pd.DataFrame(records)
    z["flag"] = (z.z > 3) & z.clean
    z["family_p"] = np.minimum(1, norm.sf(z.z) * z.clean.sum())
    # Two dates in the same window or both synthetic bands are one trial
    # of persistence. Require two distinct visits for a repeated event.
    ok = z[z.flag].groupby("wd").v.nunique()
    z["repeated"] = z.wd.map(ok).fillna(0) >= 2
    return z


def campaign_pair(g, k, floor, star, pair=None):
    a = g[g.det == k]
    if a.v.nunique() < 2:
        return None
    v0, v1 = pair or (a.v.min(), a.v.max())
    u = a[a.v == v0].set_index("c")
    v = a[a.v == v1].set_index("c")
    common = u.index.intersection(v.index)
    if len(common) < 3:
        return None

    def estimate(p):
        z = p.loc[common]
        return (z.f - star(z.wl)).mean(), np.sqrt(covariance(z, floor).sum()) / len(z)

    l, el = estimate(u)
    h, eh = estimate(v)
    return {
        "v0": int(u.v.iloc[0]),
        "v1": int(v.v.iloc[0]),
        "N": len(common),
        "threshold_fraction": 6 * np.hypot(el, eh) / abs(l + h) if l + h else np.nan,
        "early": l,
        "late": h,
        "e0": el,
        "e1": eh,
        "z": (h - l) / np.hypot(el, eh),
    }


def common_pair(g):
    """Choose before inspecting flux. Require matched bins in BOTH detectors."""
    choices = []
    epochs = g[g.det.isin([4, 5])].groupby("v").mjd.mean()
    channels = {(v, k): set(p.c) for (v, k), p in g.groupby(["v", "det"])}
    for a, b in combinations(epochs.index, 2):
        if all(len(channels.get((a, k), set()) & channels.get((b, k), set())) >= 3 for k in (4, 5)):
            choices.append((epochs[b] - epochs[a], a, b))
    if choices:
        return max(choices)[1:]


def states(obj, prepared):
    _x, floor, screen, _field, spectra, _hist, _syn, _quiet = prepared
    rows = []
    triggers = {}
    for n, g in spectra.items():
        _, star = atmosphere(n, obj["stars"][n], obj, g)
        # C compares SPHEREx alone. Literature WISE crowding vetoes B only.
        clean = bool(screen.loc[n, "blend_ok"])
        for rule, pair in [("frozen", None), ("common", common_pair(g))]:
            if rule == "common" and pair is None:
                continue
            out = {k: campaign_pair(g, k, floor, star, pair) for k in (4, 5, 6)}
            eligible = bool(
                clean and out[4] and out[5] and all(out[4][j] == out[5][j] for j in ("v0", "v1"))
            )
            passes = (
                eligible and out[4]["z"] * out[5]["z"] > 0 and min(abs(out[4]["z"]), abs(out[5]["z"])) > 3
            )
            for k, h in out.items():
                if h:
                    rows.append(
                        dict(wd=n, det=k, rule=rule, clean=clean, eligible=eligible, trigger=passes, **h)
                    )
            if passes:
                triggers.setdefault(rule, []).append(n)
    return pd.DataFrame(rows), triggers
