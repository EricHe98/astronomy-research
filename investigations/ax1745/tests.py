"""Retrospective systematics. None change the original sample cuts."""

import numpy as np
import pandas as pd
from scipy.special import xlogy
from clocks import ROOT, DAY, T0, P, DUR, HALF, measure, pred, cut, frames, accept
from models import moments


def profile(v, down=False):
    # A gradual rise with independently levelled plateaux. Search all
    # admitted times for each rise length with levels profiled by EM.
    live, y = v[:2]
    if down:
        live, y = live[::-1], y[::-1]
    E = np.r_[0, np.cumsum(live)]
    Y = np.r_[0, np.cumsum(y)]
    k = np.arange(HALF - 360, HALF + 361)
    used = (E[k] >= 180) & (E[-1] - E[k] >= 180) & (E[k + 20] - E[k - 20] >= 36)
    if not np.any(used):
        return np.nan, np.nan
    k = k[used]
    best = (-np.inf, None, None)
    for rise in [2, 6, 12, 20, 30, 45, 60]:
        L = k - rise // 2
        R = L + rise
        i = np.arange(rise)
        m = y[L[:, None] + i]
        f = (i + 0.5) / rise
        ex = E[L] + live[L[:, None] + i] @ (1 - f)
        z = Y[L].clip(1.0) / E[L].clip(1.0)
        u = (Y[-1] - Y[R]).clip(1.0) / (E[-1] - E[R]).clip(1.0)
        for _ in range(12):
            den = z[:, None] * (1 - f) + u[:, None] * f
            frac = (z[:, None] * (1 - f)) / den.clip(1e-14)
            yz = Y[L] + (m * frac).sum(axis=1)
            z = yz / ex
            u = (Y[-1] - yz) / (E[-1] - ex)
        mod = z[:, None] * (1 - f) + u[:, None] * f
        ll = xlogy(Y[L], z) + xlogy(Y[-1] - Y[R], u) + xlogy(m, mod).sum(axis=1)
        ll[u <= z] = -np.inf
        j = int(np.argmax(ll))
        if ll[j] > best[0]:
            best = (ll[j], k[j] + rise / 2 - rise // 2, rise)
    if best[1] is None:
        return np.nan, np.nan
    return (2 * HALF - best[1] if down else best[1]), best[2]


def diagnostics(stem):
    keep = moments(stem)
    out = []
    for r, d in frames(stem):
        rows = keep[keep.key == r["key"]]
        for t in rows.itertuples():
            n = t.cycle
            org, w = cut(r, d, pred(n))
            base = org - pred(n)
            ing, wd = cut(r, d, pred(n) - DUR)
            if not np.isfinite(t.lag):
                out.append(dict(cycle=n, inst=r["inst"], egress=np.nan))
                continue
            k = round(t.lag - base)

            # Net spectrum of the step, stationary contamination cancels.
            def rate(a):
                return w[1:, a].sum(axis=1) / max(1, w[0, a].sum())

            delta = rate(slice(k + 50, None)) - rate(slice(None, k - 50))
            details = {}
            for c, name in enumerate(
                ["hard", "annulus", "bg", "core", "a", "b"], start=2
            ):
                if c < len(w):
                    details[name + "_ok"] = accept(measure(w, c))
            fit, rise = profile(w)
            # Require counts on both sides for the opposite limb.
            g = measure(wd, down=True)
            first = profile(wd, down=True)[0] if accept(g) else np.nan
            # Restrict to the central +/-400 s around the unchanged prediction.
            inner = w.copy()
            inner[:, : HALF - 400] = 0
            inner[:, HALF + 400 :] = 0
            short = measure(inner)
            out.append(
                dict(
                    cycle=n,
                    inst=r["inst"],
                    egress=T0 + (pred(n) + t.lag) / DAY,
                    step_rate=delta[0],
                    hard_fraction=delta[1] / delta[0] if delta[0] > 0 else np.nan,
                    core_rate=delta[4],
                    bg_rate=delta[3],
                    ramp=base + fit,
                    rise=rise,
                    ramp_in=ing + first + DUR - pred(n),
                    short=base + short["step"] if short else np.nan,
                    **details
                )
            )
    return keep.merge(pd.DataFrame(out), on=["cycle", "inst"], validate="one_to_one")


def control(stem):
    # Step searches away from either contact. Split at gaps and remove
    # 300 s of padding on each side of the predicted eclipse.
    rows = []
    for r, d in frames(stem):
        if d is None:
            continue
        valid = d[0] > 0.999
        tt = np.arange(len(valid)) + r["left"] + 0.5
        phase = tt - pred(np.rint(tt / P))
        valid &= (phase < -DUR - 300) | (phase > 300)
        edges = np.flatnonzero(np.diff(np.r_[False, valid, False]))
        for start, stop in edges.reshape(-1, 2):
            for t in range(start, stop - 2 * HALF + 1, 2 * HALF):
                v = d[:, t : t + 2 * HALF]
                s = measure(v)
                rows.append(
                    dict(
                        obsid=r["obsid"],
                        inst=r["inst"],
                        mjd=T0 + (r["left"] + t + HALF) / DAY,
                        score=s["score"],
                        hit=accept(s),
                        ratio=s["high"] / max(s["low"], 1e-6),
                    )
                )
    return pd.DataFrame(rows)


def image_check():
    # Equal weight per event. Return count/s differences, sampled noise and
    # aperture centroids, in detector-sky orientation (+x to the west).
    from models import sample

    nu = sample(["nustar"])
    stacks = []
    var = []
    shift = []
    y, x = np.mgrid[-140:141:5, -140:141:5]
    r = np.hypot(x, y)
    with np.load(ROOT / "images.npz") as f:
        for n in nu.cycle:
            rate = 0.0
            sq = 0.0
            for ch in "AB":
                a = f[str(n) + ch]
                t = f[str(n) + ch + "_time"][:, None, None]
                rate = rate + np.diff(a / t, axis=0)[0]
                sq = sq + (a / t**2).sum(axis=0)
            mask = r <= 30
            w = rate * mask
            shift.append(
                [
                    n,
                    (x * w).sum() / w.sum(),
                    (y * w).sum() / w.sum(),
                    rate[mask].sum(),
                    rate[(r > 37.5) & (r <= 60)].sum(),
                    rate[np.hypot(x + 63.5, y - 47.8) <= 30].sum(),
                ]
            )
            stacks.append(rate)
            var.append(sq)
    return (
        np.array(stacks),
        np.array(var),
        pd.DataFrame(
            shift, columns=["cycle", "west", "north", "central", "wings", "maxi"]
        ),
    )
