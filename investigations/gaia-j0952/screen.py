"""Detect steep changes within Gaia visits. No input periods or sky positions."""

import warnings

import numpy as np
import pandas as pd

from archive import MANIFEST, SID, P, batch, images, series, target


def shape(stamp, strict=True, detail=False, sign=1):
    t, f, e, flags = stamp
    good = np.isfinite(t + f + e) & (e > 0) & ((flags == 0) if strict else True)
    good &= (good.sum(axis=1) >= 5)[:, None]
    base = np.nanmedian(np.where(good, f, np.nan), axis=0)
    good &= np.isfinite(base) & (base > 0)
    y = np.where(good, sign * (1 - f / base), np.nan)
    err = np.where(good, e / base, np.nan)
    np.arange(9)
    # Treat the across-visit scatter on the side opposite dimming as
    # intrinsic variation. Subtract the typical measurement variance.
    valid = good.sum(1) >= 5
    n = int(valid.sum())
    if n < 15:
        return dict(n=n, trigger=False)
    med = np.nanmedian(y, axis=1)
    stat = np.nanmedian(err, axis=1)
    sigma = max(0.006, 1.4826 * np.nanmedian(abs(np.diff(y, axis=1))) / np.sqrt(2))
    err = np.maximum(err, 0.8 * sigma)
    err = np.maximum(err, 0.75 * np.nanmedian(err, axis=1)[:, None])
    extra = max(
        0.01,
        np.sqrt(
            max(
                0.0,
                min(-np.nanquantile(med, 0.16), 1.4826 * np.nanmedian(abs(med - np.nanmedian(med))))
                ** 2
                - np.nanmedian(stat) ** 2 / 5,
            )
        ),
    )
    # Suppress single deviant CCDs, but do not censor truly dark visits.
    yp = np.nan_to_num(np.clip(y, med[:, None] - 3.5 * err - 0.08, med[:, None] + 3.5 * err + 0.08))
    w = np.where(good, 1 / err**2, 0.0)

    def prefix(v):
        return np.c_[np.zeros(len(t)), np.cumsum(v, axis=1)]

    W = prefix(w)
    Y = prefix(w * yp)
    N = prefix(good.astype(float))
    i, j = np.triu_indices(10, k=3)
    den = np.maximum(W[:, j] - W[:, i], 1.0e-20)
    dep = (Y[:, j] - Y[:, i]) / den
    length = N[:, j] - N[:, i]
    # Require independent CCD support on the dim side.
    support = prefix((y > 0.04).astype(int))
    stat = dep / np.sqrt(1 / den + extra**2)
    ok = (length >= 3) & (dep >= 0.08) & (support[:, j] - support[:, i] >= np.ceil(length * 0.60))
    stat = np.where(ok, stat, 0.0)
    b = stat.argmax(axis=1)
    r = np.arange(len(t))
    loss = dep[r, b]
    full = stat[r, b]
    # Contrast across a break. The two sections share the same visit.
    start = np.arange(2, 8)
    u = np.maximum(W[:, start], 1.0e-20)
    v = np.maximum(W[:, [-1]] - W[:, start], 1.0e-20)
    l = Y[:, start] / u
    h = (Y[:, [-1]] - Y[:, start]) / v
    z = abs(l - h) / np.sqrt(1 / u + 1 / v + 0.012**2)
    ok = (
        (N[:, start] >= 2)
        & (N[:, [-1]] - N[:, start] >= 2)
        & (np.maximum(l, h) > 0.09)
        & (abs(l - h) > 0.08)
    )
    edge = np.where(ok, z, 0.0).max(axis=1)
    ts = np.nanmedian(np.where(good, t, np.nan), axis=1)
    score = np.maximum(full, edge)
    ix = []
    for k in np.argsort(-score):
        if score[k] < 2:
            break
        if all(abs(ts[k] - ts[p]) > 1 for p in ix):
            ix.append(k)
    peak, next_, third = (list(score[ix]) + [0.0] * 3)[:3]
    trigger = peak >= 6 or (peak >= 4.6 and next_ >= 3.5) or third >= 3.4
    summary = dict(
        n=n,
        trigger=bool(trigger),
        first=peak,
        second=next_,
        third=third,
        sig=sigma,
        visit=extra,
        edge=edge.max(),
        fade=full.max(),
        n4=sum(score[ix] >= 4),
        depth=max(loss[ix], default=0.0),
    )
    if detail:
        return summary, pd.DataFrame(
            dict(time=ts, score=score, drop=loss, visit=med, edge=edge, full=full)
        )
    return summary


def templates():
    # Linear ingress/egress in units of a CCD crossing, truncated by the visit.
    # A step, a ramp, and a resolved minimum are all allowed.
    x = np.arange(9)
    v = []
    for width in [1.5, 3.0, 5.0, 8.0]:
        for mid in np.arange(1.5, 7.0, 0.5):
            ramp = np.clip((x - mid) / width + 0.5, 0, 1)
            v.extend([ramp, ramp[::-1]])
            for flat in [0.0, 2.0]:
                v.append(np.clip(1 - (abs(x - mid) - flat / 2) / width, 0, 1))
    u = np.unique(v, axis=0)
    return u


PROFILES = templates()


def changes(stamp, sign=1):
    t, f, e, flag = stamp
    good = (flag == 0) & np.isfinite(f + t + e) & (e > 0)
    good &= (good.sum(1) >= 5)[:, None]
    base = np.nanmedian(np.where(good, f, np.nan), axis=0)
    good &= np.isfinite(base) & (base > 0)
    y = np.where(good, sign * (1 - f / base), np.nan)
    sig = max(0.006, 1.4826 * np.nanmedian(abs(np.diff(y, axis=1))) / np.sqrt(2))
    err = np.where(good, np.maximum(e / base, 0.85 * sig), np.nan)
    err = np.maximum(err, 0.8 * np.nanmedian(err, axis=1)[:, None])
    w = np.where(good, err**-2, 0.0)
    profiles = PROFILES.T
    # Downweight isolated CCD excursions irrespective of their sign.
    med = np.nanmedian(y, axis=1)
    yy = np.nan_to_num(np.clip(y, med[:, None] - 3.5 * err - 0.1, med[:, None] + 3.5 * err + 0.1))
    norm = w.sum(1).clip(1.0e-12)
    av = (w * yy).sum(1) / norm
    y2 = (w * (yy - av[:, None]) ** 2).sum(1)
    centre = (w @ profiles) / norm[:, None]
    var = (w @ (profiles**2) - norm[:, None] * centre**2).clip(1.0e-12)
    cross = (w * (yy - av[:, None])) @ profiles
    delta = cross / var
    level = av[:, None] - centre * delta
    lo = np.where(good[:, :, None], profiles[None], np.inf).min(axis=1)
    hi = np.where(good[:, :, None], profiles[None], -np.inf).max(axis=1)
    span = hi - lo
    # At least two distinct CCDs must support each side.
    high = (profiles[None] >= hi[:, None, :] - 0.30 * span[:, None, :]) & good[:, :, None]
    low = (profiles[None] <= lo[:, None, :] + 0.30 * span[:, None, :]) & good[:, :, None]
    valid = (span > 0.45) & (high.sum(1) >= 2) & (low.sum(1) >= 2)
    # Protect against a lone bright spike next to an ordinary baseline.
    dark = high & (y[:, :, None] >= 0.045)
    valid &= (dark.sum(1) >= 2) & (level + delta * hi > 0.085) & (level + delta * hi <= 1.18)
    valid &= (delta * span >= 0.08) & (level + delta * lo >= -np.maximum(0.20, 2 * sig))
    bad = (y2[:, None] - cross**2 / var).clip(0) / np.maximum(2, good.sum(1) - 2)[:, None]
    z = np.where(valid, delta / np.sqrt(1 / var + 0.012**2) / np.sqrt(np.maximum(1, bad / 2)), 0.0)
    k = z.argmax(1)
    j = np.arange(len(t))
    score = z[j, k]
    # Store fractional loss at each fitted extreme and edge direction.
    return pd.DataFrame(
        dict(
            time=np.nanmedian(np.where(good, t, np.nan), 1),
            edge=score,
            dim=np.where(score > 0, (level + delta * hi)[j, k], 0),
            bright=np.where(score > 0, (level + delta * lo)[j, k], 0),
            form=np.where(score > 0, k, -1),
            mean=av,
            n=good.sum(1),
        )
    )


def separated(x, key):
    ix = []
    for i in np.argsort(-x[key].to_numpy()):
        if x.at[i, key] <= 0:
            break
        if all(abs(x.at[i, "time"] - x.at[k, "time"]) > 1 for k in ix):
            ix.append(i)
    return x.loc[ix].reset_index(drop=True)


def rating(a):
    out = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for sign, prefix in [(1, ""), (-1, "reverse_")]:
            s, b = shape(a, detail=True, sign=sign)
            t = changes(a, sign)
            t["fade"] = b.full
            t["either"] = np.maximum(b.full, t.edge)
            u = separated(t, "edge")
            e = np.r_[u.edge.to_numpy(), np.zeros(3)]
            d = np.r_[separated(t, "either").either.to_numpy(), np.zeros(3)]
            # Rank for independent review, not posterior odds. Require
            # repetition across different days and a resolved edge.
            okay = e[0] >= 4 and d[1] >= 3.5 and (e[1] >= 3 or d[1] >= 5)
            rank = (
                min(e[0], 10)
                + min(e[1], 8)
                + 0.7 * min(e[2], 7)
                + 0.8 * min(d[1], 9)
                + 0.5 * min(d[2], 7)
            )
            out.update(
                {
                    prefix + k: v
                    for k, v in dict(
                        G1=e[0],
                        G2=e[1],
                        G3=e[2],
                        D2=d[1],
                        D3=d[2],
                        deep=max(u.dim, default=0.0),
                        many=sum(e >= 3.5),
                        rank=rank,
                        repeat=okay,
                    ).items()
                }
            )
    out["priority"] = out["rank"] - 0.45 * out["reverse_rank"]
    return out


from astropy.time import Time

JAN16 = Time("2016-01-01", scale="utc").tdb.jd - 2459000.5


def trajectories(a):
    b = a
    t, v, e, flags = b
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h = changes(b)
        info = shape(b, detail=True)
        if isinstance(info, dict):
            return pd.DataFrame()
        _, y = info
        valid = (flags == 0) & (e > 0) & np.isfinite(v + e + t)
        flux = np.where(valid, v, np.nan)
        flux /= np.nanmedian(flux, 0)
        h["excursion"] = np.nanmax(flux, axis=1)
        h["late"] = h.time >= JAN16
        h["strength"] = np.maximum(h.edge, y.full)
        h["full"] = y.full
        h["rising"] = h.form.map(
            lambda k: PROFILES[int(k)].max() - PROFILES[int(k), -1] >= 0.50 if k >= 0 else False
        )
        h["falling"] = h.form.map(
            lambda k: PROFILES[int(k)].max() - PROFILES[int(k), 0] >= 0.50 if k >= 0 else False
        )
        h["low"] = 1 - np.nanmin((flux[:, :-1] + flux[:, 1:]) / 2, axis=1)
        h["clean"] = h.excursion.lt(1.8) & h.low.ge(0.1) & h.n.ge(5)
        return h


def summarize(a):
    z = trajectories(a)
    if not len(z):
        return dict(two=False)
    d = z[z.clean & ((z.full >= 5) | (z.edge >= 3.5))].copy()
    h = d[d.rising & (d.edge >= 3.5)]
    l = d[d.falling & (d.edge >= 3.5)]
    days = separated(d.reset_index(drop=True), "strength")
    r = h.edge.max() if len(h) else 0.0
    f = l.edge.max() if len(l) else 0.0
    # Keep an additional flag for one-sided or fully covered events.
    both = any(abs(t - s) > 1 for t in h.time for s in l.time)
    two = len(days) >= 2 and d.late.any() and max(r, f) >= 4 and r >= 3.5
    return dict(
        two=two,
        opposing=both,
        rise=r,
        fall=f,
        events=len(days),
        late_events=days.late.sum(),
        full7=sum(days.full >= 5),
        maxdark=d.low.max(),
        spikes=sum(z.excursion >= 1.8),
        strong_rises=sum(h.edge >= 5),
        strong_falls=sum(l.edge >= 5),
    )


def seq(s):
    return np.fromstring(str(s)[1:-1].replace("null", "nan"), sep=",")


def nuclear(v):
    out = np.full((len(v), 8, 6), np.nan)
    for i, r in v.iterrows():
        if r.g_class not in [2, 3]:
            continue
        width = 12 if r.g_class == 3 else 18
        d = seq(r.af19_samples)[width - 6 :].reshape(-1, width)
        d = d[:, width // 2 - 6 : width // 2 + 6]
        bg = np.c_[np.mean(d[:, :2], axis=1), np.mean(d[:, -2:], axis=1)]
        minbg = bg.min(1)
        # Max central 5 samples, avoiding 2 outermost samples on each side.
        core = np.max([d[:, j : j + 5].sum(1) for j in [2, 3, 4, 5]], axis=0)
        spread = abs(bg[:, 0] - bg[:, 1])
        spread = np.divide(
            spread, core - 5 * minbg, out=np.full(len(d), np.nan), where=core - 5 * minbg > 0
        )
        out[i, : len(d), :] = np.c_[
            core - 5 * minbg,
            spread,
            minbg,
            core,
            12 * 4.42 * seq(r.background)[2 : len(d) + 2],
            d[:, 3:9].max(1) - minbg,
        ]
    return out


def candidates(a):
    v = trajectories(a)
    if v.empty:
        return v
    return v[v.clean & ((v.full >= 5) | (v.edge >= 3.5))]


def supported(a, order, sid):
    img = images(sid)
    data = nuclear(img.reindex(order.transit_id).reset_index())
    z = trajectories(a)
    k = sid
    ids = order.transit_id.tolist()
    if z.empty:
        return []
    t, f, e, warn = a
    valid = (warn[:, 1:] == 0) & (e[:, 1:] > 0) & np.isfinite((t + f + e)[:, 1:])

    def scale(arr):
        v = np.where(valid & (arr > 0), arr, np.nan)
        return np.where(valid, arr / np.nanmedian(v, 0), np.nan)

    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        y = scale(f[:, 1:])
        core = scale(data[:, :, 0])
        peak = scale(data[:, :, 5])
        asym = data[:, :, 1]
        for j in z[z.clean & ((z.full >= 5) | (z.edge >= 3.5))].index:
            pair = 0.5 * (y[j, 1:] + y[j, :-1])
            if not np.isfinite(pair).any():
                continue
            i = np.nanargmin(pair)
            loss = 1 - pair[i]
            ext = lambda arr: 1 - np.mean(arr[j, i : i + 2])
            depth = ext(core)
            ok = loss >= 0.10 and depth >= 0.06 and depth >= 0.5 * loss
            rows.append(
                dict(
                    tag=k,
                    visit=j,
                    tid=ids[j],
                    time=z.time.iloc[j],
                    index=i + 2,
                    catalog=loss,
                    core=depth,
                    peak=ext(peak),
                    strength=z.strength.iloc[j],
                    asym=np.max(asym[j, i : i + 2]),
                    base=np.nanmedian(asym[valid]),
                    keep=bool(ok),
                )
            )
    return rows


def scan(a):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        up = shape(a)
        down = shape(a, sign=-1)
        repeat = reverse = False
        selected = False
        if up["trigger"] or down["trigger"]:
            stats = rating(a)
            repeat = bool(up["trigger"] and stats["repeat"])
            reverse = bool(down["trigger"] and stats["reverse_repeat"])
            if repeat:
                test = summarize(a)
                selected = bool(test["two"] and test["opposing"])
        return dict(usable=up["n"] >= 15, repeat=repeat, reverse=reverse, selected=selected)


def events(sid=SID):
    order = target(sid)
    a = series(order)
    rows = pd.DataFrame(supported(a, order, sid))
    return a, rows.loc[rows.keep, "visit"].to_numpy()


def survey(region="search"):
    q = MANIFEST[MANIFEST.role.eq("search") == (region == "search")]
    rows = []
    for name, b in q.groupby("batch"):
        records = batch(name)
        for r in b.itertuples():
            order = (
                records[records.source_id == r.source_id]
                .sort_values("transit_id")
                .reset_index(drop=True)
            )
            if order.empty:
                rows.append(
                    dict(
                        source_id=r.source_id,
                        usable=False,
                        repeat=False,
                        reverse=False,
                        selected=False,
                        n=0,
                    )
                )
                continue
            a = series(order)
            s = scan(a)
            trigger = s["selected"] if region == "search" else s["repeat"]
            visits = pd.DataFrame(supported(a, order, r.source_id)) if trigger else pd.DataFrame()
            hits = visits[visits.keep] if len(visits) else visits
            n = len(hits)
            rows.append(
                dict(
                    source_id=r.source_id,
                    **s,
                    n=n,
                    distinct=n >= 2 and hits.time.max() - hits.time.min() > 1,
                )
            )
        print(name, len(rows), flush=True)
    y = pd.DataFrame(rows)
    y.to_csv(P / (region + "_replay.csv"), index=False)
    print(y[["usable", "repeat", "reverse", "selected", "distinct"]].sum(), flush=True)
    print(y[y.n >= 8].to_string(index=False))
    return y


if __name__ == "__main__":
    import sys

    survey(sys.argv[1] if len(sys.argv) > 1 else "search")
