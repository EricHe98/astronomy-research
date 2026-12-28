"""Differential LCO light and independent estimates by campaign."""

import warnings

import numpy as np

from clock import F, phase, unit

LABELS = ["Dec22–Jan23", "Jan24", "Mar24", "Jun25"]


def reduce(ledger, star=0, ap=6):
    t = ledger["t"]
    df = ledger["day"]
    camera = ledger["camera"]
    exp = ledger["exp"]
    season = np.select([df < "2024", df < "2024-02", df < "2025"], [0, 1, 2], 3)
    i = 0 if ap == 6 else 2
    v = ledger["phot"].astype(float)
    counts = v[:, :, i]
    dy = v[:, :, i + 1] / counts
    log = np.log(counts / exp[:, None])
    visits = np.unique(np.char.add(df, camera), return_inverse=True)[1]
    out = []
    for j in np.unique(visits):
        a = np.flatnonzero(visits == j)
        if len(a) < 40:
            continue
        # Reference selection doesn't use the target in any channel.
        use = np.flatnonzero(np.isfinite(log[a]).mean(0) >= 0.7)
        use = use[(use != 0) & (use != star)]
        if len(use) < 3:
            continue
        ref = log[a][:, use]
        ref -= np.nanmedian(ref, axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            diff = ref - np.nanmedian(ref, axis=1, keepdims=True)
            scatter = 1.4826 * np.nanmedian(
                abs(diff - np.nanmedian(diff, axis=0)), axis=0
            )
            accept = scatter <= 0.035
            if accept.sum() < 3:
                continue
            rn = np.isfinite(ref[:, accept]).sum(axis=1)
            comp = np.nanmedian(ref[:, accept], axis=1)
            z = log[a, star] - comp
            floor = np.nanmedian(scatter[accept]) * 1.253 / np.sqrt(np.maximum(1, rn))
            s = np.hypot(dy[a, star], floor)
            good = (rn >= 3) & np.isfinite(z + s) & (s > 0)
            if good.sum() < 40:
                continue
            y = 1 - np.exp(z - np.median(z[good]))
            mad = 1.4826 * np.median(abs(y[good]))
            good &= (abs(y) < 6 * mad) & (s < 3 * np.median(s[good]))
        if good.sum() < 40 or np.ptp(t[a[good]]) < 1 / 24:
            continue
        # Account for excess point scatter on the local time scale.
        o = np.argsort(t[a[good]])
        dy0 = np.diff(y[good][o])
        empirical = 1.4826 * np.median(abs(dy0 - np.median(dy0))) / np.sqrt(2)
        s *= max(1, empirical / np.median(s[good]))
        out.append(
            np.column_stack([t[a], y, s, exp[a], np.full(len(a), j), season[a], a])[
                good
            ]
        )
    return np.vstack(out)


def fit(curve, f=F):
    t, y, s, ex, v, _sea, _idx = curve.T
    design = unit(t * f) * np.sinc(ex[:, None] * f / 86400)
    for k in np.unique(v):
        sel = v == k
        x = t[sel] - t[sel].mean()
        base = np.column_stack([np.ones(len(x)), x, x**2])
        w = 1 / s[sel, None]
        design[sel] -= base @ np.linalg.lstsq(base * w, design[sel] * w, rcond=None)[0]
    wt = design.T / s**2
    inv = np.linalg.inv(wt @ design)
    z = inv @ wt @ y
    a = np.linalg.norm(z)
    residual = y - design @ z

    # For each visit, the projected design is orthogonal to the baseline.
    def cluster(group):
        u, ii = np.unique(group, return_inverse=True)
        parts = np.zeros((len(u), 2))
        np.add.at(parts, ii, (inv @ wt * residual).T)
        return np.linalg.norm(parts, ord=2) * np.sqrt(len(u) / (len(u) - 1))

    scales = [np.sqrt(np.linalg.norm(inv, ord=2)), cluster(v), cluster(np.floor(t))]
    err = max(scales)
    epoch = np.average(t, weights=1 / s**2)
    return {
        "t": epoch,
        "z": z,
        "amp": a,
        "ph": phase(z),
        "err": err,
        "scales": scales,
        "n": len(t),
        "nights": len(np.unique(np.floor(t))),
        "vis": len(np.unique(v)),
    }


def matched(curve):
    """Jan/Mar control for sampling the long pattern at different phases."""
    from clock import LONG, wrap

    def paired(v):
        ij = np.floor((v[:, 0] / LONG % 1) * 65).astype(int)
        occ = np.array([np.bincount(ij[v[:, 5] == k], minlength=65) for k in (1, 2)])
        common = occ.min(0) >= 10
        out = []
        for k in (1, 2):
            take = common[ij] & (v[:, 5] == k)
            u = v[take].copy()
            # Equal precision weight per common 23-minute piece of the
            # 25 h cycle in both campaigns, retaining separate visit trends.
            inv = u[:, 2] ** -2
            norm = np.bincount(ij[take], weights=inv, minlength=65)
            u[:, 2] *= np.sqrt(norm[ij[take]] / norm[common].mean())
            out.append(fit(u))
        return common.sum(), out

    n, rs = paired(curve)
    delta = wrap(rs[1]["ph"] - rs[0]["ph"])
    drops = []
    nights = np.floor(curve[:, 0])
    for day in np.unique(nights[np.isin(curve[:, 5], [1, 2])]):
        _, small = paired(curve[nights != day])
        drops.append(wrap(small[1]["ph"] - small[0]["ph"] - delta))
    se = np.std(drops) * np.sqrt(len(drops) - 1)
    return n, rs, delta, se
