"""Differential LCO light and independent estimates by campaign."""

import warnings

import numpy as np

from clock import GROUND, F, phase, unit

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


def reports():
    with np.load("sinistro.npz") as ledger:
        for j in range(9):
            for ap in [6, 4] if j == 0 else [6]:
                a = reduce(ledger, j, ap)
                print(j, ap, len(a))
                for k in range(4):
                    v = a[a[:, 5] == k]
                    r = fit(v)
                    print(
                        LABELS[k],
                        r["n"],
                        r["vis"],
                        r["nights"],
                        np.round(
                            [
                                r["t"],
                                1000 * r["amp"],
                                1000 * r["err"],
                                r["ph"],
                                r["amp"] / r["err"],
                            ],
                            4,
                        ),
                    )
        a = reduce(ledger)
        r = fit(a[np.isin(a[:, 5], [1, 2])], GROUND)
        print("joint ground", r)


if __name__ == "__main__":
    reports()
