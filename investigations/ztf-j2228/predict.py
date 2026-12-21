"""Evaluate the sealed ground predictions. Only scale and baselines are free."""

import numpy as np
import pandas as pd
from archive import J, bjd, gaia, panstarrs
from astropy.time import Time
from clock import adjustment, lock

A, D = 337.112748, 49.821239


def visits(stamp, strict, equal=False):
    t, f, e, flag = stamp
    ok = np.isfinite(t + f + e) & (e > 0)
    if strict:
        ok &= flag == 0
    ok &= (ok.sum(axis=1) >= 5)[:, None]
    loc = np.nanmedian(np.where(ok, f, np.nan), axis=0)
    if not np.all(loc > 0):
        raise ValueError(loc)
    signal = f / loc - 1
    noise = np.where(ok, e / loc, np.nan)
    floor = np.nanmedian(noise) * 0.75
    w = ok.astype(float) if equal else np.where(ok, 1 / np.maximum(floor, noise) ** 2, 0.0)
    keep = w.sum(axis=1) > 0
    w = w[keep]
    ws = w.sum(axis=1)
    weights = w / ws[:, None]
    mean = np.nansum(weights * signal[keep], axis=1)
    mid = np.nansum(weights * t[keep], axis=1)
    err = np.full(len(ws), 0.05) if equal else np.sqrt(0.02**2 + 1 / ws)
    j = mid.argsort()
    return dict(
        mid=mid[j],
        t=np.nan_to_num(t[keep][j]),
        w=weights[j],
        y=mean[j],
        err=err[j],
        order=np.flatnonzero(keep)[j],
        n=ok.sum(axis=1)[keep][j],
    )


def projection(v, z):
    # Average over the actual time of each live CCD. Blur the ground
    # waveform by the phase uncertainty of the timing extrapolation.
    t = v["t"]
    dt = t - z["mid"]
    x = dt / z["span"]
    g = adjustment(x, z["which"], z["cut"])

    def phase(m):
        return m["df"] * x + m["q"] * g

    p = (dt * z["f"]) % 1 + phase(z)
    sigma = np.std([phase(u) for u in z["jack"]], axis=0) * np.sqrt(len(z["jack"]) - 1)
    sigma = np.hypot(sigma, z["f"] * 4.0 / 86400.0)
    h = np.arange(1, z["nh"] + 1)
    phi = p[:, :, None] * h
    smear = np.sinc(4.42 * z["f"] / 86400 * h) * np.exp(
        -2 * np.pi**2 * (sigma[:, :, None] * h) ** 2
    )
    a, b = np.split(np.asarray(z["coef"]), 2)
    c = (a - 1j * b) * np.sum(v["w"][:, :, None] * smear * np.exp(2j * np.pi * phi), axis=1)
    return c


def lines(y, e, p, groups):
    w = 1 / e**2
    orig = np.average(p, weights=w)
    p = p - orig
    b = np.average(y, weights=w)
    top = np.sum(w * (y - b) * p)
    den = np.sum(w * p**2)
    amp = top / den
    gain = max(0.0, top) ** 2 / den
    return dict(
        amp=amp,
        err=den**-0.5,
        gain=gain,
        intercept=b - amp * orig,
        ng=len(np.unique(groups)),
        rss=np.sum(w * (y - b) ** 2) - gain,
    )


def uncertainty(y, e, p, groups):
    full = lines(y, e, p, groups)

    def drop(i):
        m = groups != i
        return lines(y[m], e[m], p[m], groups[m])

    a = pd.DataFrame([drop(i) for i in np.unique(groups)])
    if len(a) >= 3:
        full["err"] = max(full["err"], a.amp.std(ddof=0) * np.sqrt(len(a) - 1))
    return full


def simulate(y, e, k0, k1, groups, seed=22024, N=8192):
    rng = np.random.default_rng(seed)
    # Identical random phase shifts in both forecasts and for all close
    # observations in a group. Preserve every measured flux and its error.
    g, idx = np.unique(groups, return_inverse=True)
    w = 1 / e**2
    b = y - np.average(y, weights=w)

    def gain(m, b):
        z = m - np.sum(m * w, axis=-1, keepdims=True) / sum(w)
        return np.maximum(0, np.sum(z * w * b, axis=-1)) ** 2 / np.sum(z * z * w, axis=-1)

    p0 = k0.real.sum(1)
    p1 = k1.real.sum(1)
    target = gain(p1, b)
    obs = target - gain(p0, b)
    pred = p0 - np.average(p0, weights=w)
    linear = pred * max(0.0, np.sum(pred * b * w)) / np.sum(w * pred**2)
    h = np.arange(1, k0.shape[1] + 1)
    wins = comp = wild = 0
    for i in range(0, N, 128):
        u = np.exp(2j * np.pi * rng.random((128, len(g)))[:, idx, None] * h)
        v1 = gain(np.sum((k1 * u).real, axis=-1), b)
        v0 = gain(np.sum((k0 * u).real, axis=-1), b)
        wins += int(np.sum(v1 >= target))
        comp += int(np.sum(v1 - v0 >= obs))
        signs = rng.choice([-1.0, 1.0], size=(128, len(g)))[:, idx]
        draws = linear + signs * (b - linear)
        wild += int(np.sum(gain(p1, draws) - gain(p0, draws) >= obs))
    return dict(draws=N, phase=wins, phase_difference=comp, linear_wild=wild)


def assess(v, models, qa, run_null=True):
    rows = []
    comp = []
    pred = {k: projection(v, z) for k, z in models.items()}
    start = models["all_linear"]["start"]
    t = v["mid"]
    clusters = np.cumsum(np.r_[True, np.diff(t) > 1.0])
    season = np.floor((t + 150) / 365.25).astype(int)
    detail = pd.DataFrame({k: v[k] for k in ["mid", "order", "n", "y", "err"]})
    detail["block"] = clusters
    detail["season"] = season
    for k, s in pred.items():
        detail[k] = s.real.sum(1)
    for label, mask in [("early", t < start), ("overlap", t >= start), ("whole", t > -np.inf)]:
        y = v["y"][mask]
        if len(y) < 5:
            continue
        e = v["err"][mask]
        g = clusters[mask]
        year = season[mask]
        p = {k: s.real.sum(1)[mask] for k, s in pred.items()}
        # Use the larger of reported uncertainty and the residual scatter
        # from the better of the two main models, on the same scale for both.
        base = min(lines(y, e, p["clean_" + k], g)["rss"] for k in ["linear", "quadratic"])
        infl = max(1.0, np.sqrt(base / (len(y) - 2)))
        e = e * infl
        rec = {}
        for k, m in p.items():
            z = uncertainty(y, e, m, g)
            se = uncertainty(y, e, m, year)
            z["year_se"] = se["err"]
            z["se"] = max(z["err"], z["year_se"])
            z["z"] = z["amp"] / z["se"]
            rec[k] = z
            rows.append(dict(qa=qa, sample=label, n=len(y), model=k, infl=infl, **z))
        row = dict(qa=qa, sample=label, groups=len(set(g)), seasons=len(set(year)))
        for key in ["clean", "g", "r", "all"]:
            row[key] = rec[key + "_quadratic"]["gain"] - rec[key + "_linear"]["gain"]
        for alt in ["break", "jump"]:
            row["vs_" + alt] = rec["clean_quadratic"]["gain"] - rec["clean_" + alt]["gain"]
        for name, b in [("year", year), ("group", g)]:
            values = []
            for j in np.unique(b):
                z = b != j
                if sum(z) < 3:
                    continue
                va, vb = [
                    lines(y[z], e[z], p["clean_" + k][z], g[z])["gain"]
                    for k in ["quadratic", "linear"]
                ]
                values.append(va - vb)
            row["min_" + name] = min(values, default=np.nan)
        if run_null:
            row.update(simulate(y, e, pred["clean_linear"][mask], pred["clean_quadratic"][mask], g))
        comp.append(row)
    return pd.DataFrame(rows), pd.DataFrame(comp), detail


def synthetic(models):
    # Smoke test only. The positive curve is generated independently of
    # the scoring code, using a waveform at the fitted period derivative.
    m = models["clean_quadratic"]
    rng = np.random.default_rng(109)
    t = np.linspace(-2070, -195, 93)[:, None] + (np.arange(9.0) - 4) * 4.86 / 86400.0
    d = t - m["mid"]
    f = m["f"] + m["df"] / m["span"]
    theta = 2 * np.pi * d * (f + d * m["q"] / m["span"] ** 2)
    y = np.zeros_like(t)
    for h in range(4):
        y += np.cos((h + 1) * theta) * m["coef"][h] + np.sin((h + 1) * theta) * m["coef"][4 + h]
    e = np.full_like(t, 0.06)
    v = visits((t, 1 + y + rng.normal(0, 0.06, t.shape), e, e * 0.0), True)
    r, s, d = assess(v, models, "sim", False)
    print(s.round(3).to_string(index=False))
    assert s.iloc[0].clean > 0
    print("simulation only")


def prepare(d, strict):
    sep = np.hypot((d.ra - A) * np.cos(np.deg2rad(D)), d.dec - D) * 3600
    ok = (
        (d.psfFlux > 0)
        & (d.psfFluxErr > 0)
        & (d.psfFluxErr < 0.20 * d.psfFlux)
        & (sep < 0.6)
        & (d.expTime > 0)
        & (d.filterID.between(1, 5))
    )
    if strict:
        ok &= (d.psfQf >= 0.9) & (d.psfQfPerfect >= 0.85)
    x = d[ok].sort_values("psfQfPerfect", ascending=False).drop_duplicates("obsTime")
    x = x[x.groupby("filterID").filterID.transform("size") >= 3].sort_values("obsTime").copy()
    base = x.groupby("filterID").psfFlux.transform("median")
    x["y"] = x.psfFlux / base - 1
    x["err"] = np.hypot(0.04, x.psfFluxErr / base)
    # MAST PS1 Detection.obsTime is the midpoint in TAI. The common
    # geocentric light-time routine accepts UTC. Do not add half an exposure.
    tai = x.obsTime.to_numpy()
    utc = Time(tai, format="mjd", scale="tai").utc.mjd
    offset = np.where(utc < 56109, 34.0, 35.0)  # 2012 July 1
    np.testing.assert_allclose((tai - utc) * 86400, offset, rtol=0, atol=2e-6)
    x["mid"] = bjd(utc, A, D)
    x["year"] = np.floor((x.mid + 150) / 365.25).astype(int)
    x["night"] = np.floor(utc - 0.8).astype(int)
    return x


def forecasts(x, models):
    t = x.mid.to_numpy()[:, None]
    v = dict(t=t, w=np.ones_like(t))
    pred = {}
    for k, z in models.items():
        f = z["f"] / 86400 * np.arange(1, z["nh"] + 1)
        pred[k] = projection(v, z) * np.sinc(f * x.expTime.to_numpy()[:, None]) / np.sinc(f * 4.42)
    return pred


def fit(y, e, b, p):
    w = 1 / e**2

    def demean(v):
        out = v.copy()
        for i in np.unique(b):
            m = b == i
            out[..., m] -= np.sum(v[..., m] * w[m], axis=-1, keepdims=True) / w[m].sum()
        return out

    x = demean(p)
    z = demean(y)
    num = np.sum(x * z * w, axis=-1)
    den = np.sum(x * x * w, axis=-1)
    gain = np.maximum(0.0, num) ** 2 / den
    return num / den, den**-0.5, gain, np.sum(z * z * w) - gain


def trial(x, pred, label, N=8192):
    y = x.y.to_numpy()
    e = x.err.to_numpy()
    band = x.filterID.to_numpy()
    night = x.night.to_numpy()
    year = x.year.to_numpy()
    groups, idx = np.unique(night, return_inverse=True)
    p = {k: c.real.sum(1) for k, c in pred.items()}
    primary = ["clean_" + m for m in ["linear", "break", "quadratic", "jump"]]
    ref = "clean_quadratic"
    rss = min(fit(y, e, band, p[k])[3] for k in primary)
    infl = max(1.0, np.sqrt(rss / (len(x) - len(set(band)) - 1)))
    e = e * infl

    def scores(mask):
        return {k: fit(y[mask], e[mask], band[mask], v[mask]) for k, v in p.items()}

    full = scores(np.ones(len(x), bool))
    rows = []
    for k, (a, se, g, r) in full.items():
        row = dict(
            qa=label,
            model=k,
            n=len(x),
            nights=len(groups),
            nyear=len(set(year)),
            infl=infl,
            amp=a,
            se=se,
            gain=g,
            rss=r,
            delta=full[ref][2] - g,
        )
        for name, blocks in [("year", year), ("night", night)]:
            d = [scores(blocks != b) for b in np.unique(blocks)]
            err = np.std([v[k][0] for v in d]) * np.sqrt(len(d) - 1)
            row[name + "_err"] = err
            if len(d) >= 3:
                row["se"] = max(row["se"], err)
            row[name + "_min"] = min(v[ref][2] - v[k][2] for v in d)
        row["z"] = a / row["se"]
        rows.append(row)
    rng = np.random.default_rng(70355)
    gain = {k: [] for k in primary}
    for _ in range(0, N, 128):
        offsets = rng.random((128, len(groups)))[:, idx]
        shifts = np.exp(2j * np.pi * offsets[:, :, None] * np.arange(1, 5))
        for k in gain:
            u = (shifts * pred[k]).real.sum(axis=2)
            gain[k].extend(fit(y, e, band, u)[2])
    for row in rows:
        k = row["model"]
        if k in gain:
            row.update(
                nsim=N,
                hits=sum(np.array(gain[k]) >= full[k][2]),
                vs=sum(np.subtract(gain[ref], gain[k]) >= row["delta"]),
            )
    return pd.DataFrame(rows)


def run():
    models = lock()
    synthetic(models)
    stamp = gaia()
    d = panstarrs()
    totals = []
    for label in ["strict", "inclusive", "equal", "corrected"]:
        if label == "corrected":
            v = visits(gaia(corrected=True), True)
        elif label == "equal":
            v = visits(gaia(equal=True), True, True)
        else:
            v = visits(stamp, label == "strict")
        r, s, raw = assess(v, models, label)
        raw.to_csv(J / (label + "_visits.csv"), index=False)
        r.to_csv(J / (label + "_scores.csv"), index=False)
        s.to_csv(J / (label + "_compare.csv"), index=False)
        for c in s.itertuples():
            group = r[r["sample"] == c.sample].set_index("model")
            h = group.loc["clean_quadratic"]
            totals.append(
                dict(
                    archive="Gaia",
                    sample=c.sample,
                    qa=label,
                    n=int(h.n),
                    groups=c.groups,
                    seasons=c.seasons,
                    scale=h.amp,
                    error=h.se,
                    z=h.z,
                    vs_constant=c.clean,
                    vs_break=c.vs_break,
                    vs_jump=c.vs_jump,
                    min_year=c.min_year,
                    min_group=c.min_group,
                    green=c.g,
                    red=c.r,
                    noise=h.infl,
                    draws=c.draws,
                    hits=c.phase,
                    contrast=c.phase_difference,
                    wild=c.linear_wild,
                )
            )
        if label in ("equal", "corrected"):
            continue
        x = prepare(d, label == "strict")
        p = forecasts(x, models)
        scores = trial(x, p, label)
        scores.to_csv(J / (label + "_ps_results.csv"), index=False)
        x.to_csv(J / (label + "_ps_visits.csv"), index=False)
        group = scores.set_index("model")
        q = group.loc["clean_quadratic"]
        lin = group.loc["clean_linear"]

        def diff(k):
            return group.loc[k + "_quadratic"].gain - group.loc[k + "_linear"].gain

        totals.append(
            dict(
                archive="PS1",
                sample="whole",
                qa=label,
                n=int(q.n),
                groups=int(q.nights),
                seasons=int(q.nyear),
                scale=q.amp,
                error=q.se,
                z=q.z,
                vs_constant=lin.delta,
                vs_break=group.loc["clean_break"].delta,
                vs_jump=group.loc["clean_jump"].delta,
                min_year=lin.year_min,
                min_group=lin.night_min,
                green=diff("g"),
                red=diff("r"),
                noise=q.infl,
                draws=int(q.nsim),
                hits=int(q.hits),
                contrast=int(lin.vs),
            )
        )
    results = pd.DataFrame(totals)
    results.to_csv(J / "prediction.csv", index=False, float_format="%.6f")
    print(results.round(3).to_string(index=False))


if __name__ == "__main__":
    run()
