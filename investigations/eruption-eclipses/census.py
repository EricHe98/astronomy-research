"""First-crossing statistics, alternative measurements and all-sector accounting."""

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from obtain import CONTROLS, DEVEL, LATE, FAST, Z
from measure import period, zero, reduce, locate, compare, eventstat, controls, GRID


def detrend(x, t, y):
    # High-pass at 6 d and fit the log-flux wave on the original orbital sampling.
    m, f = x[:, :2].T
    w = 2 * np.pi / 4.42
    trend = np.array([np.median(f[abs(m - v) < 3]) for v in m])
    A = np.column_stack([np.ones(len(m)), np.sin(m * w), np.cos(m * w)])
    _, a, b = np.linalg.lstsq(A, np.log(f / trend), rcond=None)[0]
    return y / np.exp(a * np.sin(t * w) + b * np.cos(t * w)), np.hypot(a, b)


def map_event(x, v, ref):
    l, t, r, F, A = v
    j = np.intersect1d(x[:, 0].round(4), ref[:, 0].round(4), return_indices=True)
    a, b = x[j[1], 1], ref[j[2], 1]
    if len(a) < 10:
        return None
    scale, offset = np.polyfit(b, a, 1)
    if scale <= 0:
        return None
    return l, t, r, F * scale + offset, A * scale


def alt(x, ev, ref):
    if x is None:
        return np.nan
    v = map_event(x, ev, ref)
    return eventstat(x, v)[1] if v is not None else np.nan


def context(x, ev):
    l, t, r, F, A = ev
    m, f = x[:, :2].T
    q = np.percentile(f, 20)
    hot = (m >= l) & (m <= r) & (f > F + 0.35 * A)
    if any(hot):
        a, b = np.flatnonzero(hot)[[0, -1]]
        sl = slice(max(0, a - 1), b + 2)
        gap = np.diff(m[sl]).max()
        duration = m[b] - m[a]
    else:
        gap = duration = np.nan
    return q, gap, duration, F <= 1.35 * q and gap <= 0.65


def info(s, t, y, alternate):
    p = period(s)
    t0 = zero(t, y, p)
    x = reduce(t, y, p, t0)
    yy, tilt = detrend(x, t, y)

    def sample(t, y):
        ok = np.isfinite(t + y)
        if ok.sum() > 100:
            return reduce(t[ok], y[ok], p, t0)

    variants = {
        "near": reduce(t, y, p, t0, inner=0.12, outer=0.16),
        "far": reduce(t, y, p, t0, inner=0.21, outer=0.29),
        "narrow": reduce(t, y, p, t0, core=0.012),
        "tilt": sample(t, yy),
    }
    variants.update(alternate)
    out = []
    from profile_check import aligned, diagnostics, gridcheck
    from pixels import EXTRA

    prof = aligned(t, y, p, x)
    tag = (
        "extra"
        if s in EXTRA
        else "control" if s in CONTROLS else "development" if s in DEVEL else "later"
    )
    for ev in locate(x):
        l, top, r, F, A = ev
        n, H, U, V, asym = eventstat(x, ev)
        q, gap, days, tight = context(x, ev)
        c = controls(t, y, p, t0, ev)
        off = np.nanmedian(c) if np.isfinite(c).sum() >= 5 else np.nan
        a = dict(
            star="Z" if s in Z else "EX",
            sector=s,
            sample=tag,
            left=l,
            peak=top,
            right=r,
            base=F,
            excursion=A,
            q20=q,
            gap=gap,
            days=days,
            complete=tight,
            levels=int(n),
            H=H,
            ingress=U,
            egress=V,
            asym=asym,
            off=off,
            net=H - off,
            wave=tilt,
        )
        a.update({name: alt(v, ev, x) for name, v in variants.items()})
        width, moment, area, diluted = diagnostics(x, ev, p, prof)
        a.update(
            width_s=width,
            centroid_s=moment,
            area_s=area,
            scaled_s=diluted,
            local=gridcheck(x, ev),
        )
        a.update(
            {f"h{int(round(100*q))}": h for q, h in zip(GRID, compare(x, ev)[:, 0])}
        )
        out.append(a)
    return x, out


def scores(df):
    for star in ["EX", "Z"]:
        for tag in ["development", "later", "combined"]:
            sub = df[(df.star == star) & (df.H.notna())]
            q = (
                sub[sub["sample"].isin(["development", "later"])]
                if tag == "combined"
                else sub[sub["sample"] == tag]
            )
            u = q.groupby("sector").median(numeric_only=True)
            if not len(u):
                continue
            yes = sum(u.H > 0) if star == "EX" else sum(u.H < 0)
            print(
                star,
                tag,
                "events",
                len(q),
                "sectors",
                len(u),
                "sign",
                yes,
                "tail",
                round(binomtest(yes, len(u), alternative="greater").pvalue, 5),
                "complete",
                int(q.complete.astype(bool).sum()),
            )
            keys = [
                k
                for k in [
                    "H",
                    "near",
                    "far",
                    "narrow",
                    "tilt",
                    "pdc",
                    "net",
                    "ingress",
                    "egress",
                    "asym",
                    "fast",
                    "pixel",
                    "small",
                    "width_s",
                    "local",
                ]
                if k in u
            ]
            print(
                " ".join(
                    f"{k}={u[k].median():.4f}/{u[k].count()}"
                    for k in keys
                    if u[k].count()
                )
            )
