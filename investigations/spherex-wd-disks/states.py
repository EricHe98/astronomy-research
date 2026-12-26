"""WISE extrapolation and held-out SPHEREx state comparisons."""

import numpy as np
import pandas as pd
from scipy.linalg import block_diag
from scipy.stats import norm

from bundle import ROSTER
from model import COOL, HOT, atmosphere, planck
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
        records.append(
            dict(
                wd=n,
                v=r.v,
                band=r.band,
                mjd=r.mjd,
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


def campaign_pair(g, k, floor, star):
    a = g[g.det == k]
    if a.v.nunique() < 2:
        return None
    u = a[a.v == a.v.min()].set_index("c")
    v = a[a.v == a.v.max()].set_index("c")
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
        "early": l,
        "late": h,
        "e0": el,
        "e1": eh,
        "z": (h - l) / np.hypot(el, eh),
    }


def fit_state(u, v, star, floor):
    # Blind the entire 3/6 pair. Use 4 and 5 only for training.
    train = [p[p.det.isin([4, 5])] for p in (u, v)]
    test = [p[p.det == 6] for p in (u, v)]
    if min(map(len, train)) < 5 or min(map(len, test)) < 2:
        return {}
    if train[0].f.mean() > train[1].f.mean():
        train.reverse()
        test.reverse()

    def arrays(group):
        x = np.concatenate([p.wl for p in group])
        which = np.arange(len(x)) >= len(group[0])
        wd = star(x)
        y = np.concatenate([p.f for p in group]) - wd
        iv = np.linalg.inv(
            block_diag(*[covariance(p, floor) for p in group]) + np.outer(0.05 * wd, 0.05 * wd)
        )
        return x, y, which, iv

    w, y, k, iv = arrays(train)
    x, d, t, inv = arrays(test)
    from scipy.optimize import nnls

    L = np.linalg.cholesky(iv).T

    def one(j):
        q = planck(w, HOT[:, None]) * (k == j)
        return np.sum((q @ iv) * q, axis=1), q @ iv @ y

    def losses(j):
        ab, dot = one(j)
        return -(np.maximum(dot, 0) ** 2) / ab

    lt, ht = losses(False), losses(True)
    pair = HOT[[lt.argmin(), ht.argmin()]]
    fixed = HOT[(lt + ht).argmin()]

    def fit(fn):
        a = fn(w, k)
        coef = nnls(L @ a, L @ y)[0]
        diff = y - a @ coef
        resid = d - fn(x, t) @ coef
        return {"train": diff @ iv @ diff, "held": resid @ inv @ resid, "amplitudes": coef.tolist()}

    def two(T):
        return lambda w, k: np.column_stack([planck(w, T[0]) * (~k), planck(w, T[1]) * k])

    res = {"scale": fit(two([fixed, fixed])), "shift": fit(two(pair))}
    res["shift"]["temperatures"] = pair.tolist()
    res["scale"]["temperature"] = fixed
    best = np.inf
    for hot in HOT[::2]:
        for c in COOL[::2]:
            if c >= hot:
                continue
            m = fit(lambda w, k, hot=hot, c=c: np.column_stack([planck(w, hot), planck(w, c) * k]))
            if m["train"] < best:
                best = m["train"]
                res["cool"] = dict(m, hot=hot, cool=c)
    return res


def states(obj, prepared):
    _x, floor, screen, _field, spectra, _hist, _syn, _quiet = prepared
    rows = []
    fits = {}
    for n, g in spectra.items():
        _, star = atmosphere(n, obj["stars"][n], obj, g)
        out = {k: campaign_pair(g, k, floor, star) for k in (4, 5, 6)}
        for k, h in out.items():
            if h:
                rows.append(dict(wd=n, det=k, clean=bool(screen.loc[n, "blend_ok"]), **h))
        if not screen.loc[n, "blend_ok"]:
            continue
        # Only the two most separated visits, same-direction corroboration.
        # Leave D6 entirely out of both the gate and the model selection.
        if (
            out[4]
            and out[5]
            and out[4]["z"] * out[5]["z"] > 0
            and min(abs(out[4]["z"]), abs(out[5]["z"])) > 3
            and all(out[4][j] == out[5][j] for j in ["v0", "v1"])
        ):
            fits[n] = fit_state(g[g.v == out[4]["v0"]], g[g.v == out[4]["v1"]], star, floor)
    return pd.DataFrame(rows), fits
