"""Replay the anonymous 50-object Gaia detection panel and injected eclipses.

The IDs and names are the test key. The detector accepts only an array of
time, flux, flux error and processing flags. It never sees a period.
"""

import gzip
import hashlib
import io
import warnings

import numpy as np
import pandas as pd
import requests
from astropy.constants import G, M_sun, R_sun, c
from timing import BASE, CACHE, Time

TEST = """tag,source_id,name
102859d0527c4c32,4488313121505902976,
1d017cce80368c0c,2930670870007166848,
1d5d0ccae5c270ca,1805522651154761088,
249af7b819bd8df7,4488756396492138880,J1749+0924
25191e5333e1e382,4489531792705096960,
25d73abc1b0a6998,1805449567994856448,
2b98e4d8cc1dc9ce,2152797244100864256,
2f5883eb2ca9042d,2134321398599160448,
388ccabae0e3d91a,2134541781964072320,J1901+5309
45c97159dabd8e9d,3402486457838073728,J0538+1953
4818f7b1f0050c26,3399126281577170560,
48587ae3ba47efa1,2152830573047438592,
4a4f5c7b803053f6,1805527736399352704,
4f7764bea22ffce8,2146666367264878592,
569c912ed451d6ad,1805450804944184960,
63ef6509baaa35d9,4488770140385709696,
6455b2514c67d7f5,2931535842067939072,
6de736a4f73be119,2146105135296699392,
6f7f8d1cb30a3655,4488739903817795456,
71bc5a90f370e9b1,1805528247497785472,
74a0a15ff5d85f69,1805631949488593152,
7d050cf68fb05087,3402866682695259776,
826757b82e7c0464,3399194038982879616,
829d4afe8f9c83a3,4488308173703147648,
87a35f9ad559d221,1805551543400732544,J2029+1534
8bf394539949a689,3402723917982876800,
8dead6dc8a69bbb3,4488765261305449856,
96baa7543ec1039f,3400825267565184896,
9addf101586cbb2a,1805629956619001728,
9cd8d42801021a5e,3402522707360108800,
9f6502cb469cc850,2134141216134290176,
a40fb3ad17e8930d,1804778999043494272,
abc38e5c4d116c3a,2931318134462314368,
b2855c0f5df124ab,4488391186832780288,
b4e3413f3a1944bd,3402488901667833728,
b675a8a9798fb914,1804768725481292288,
c4ba8e584e1f5934,2930473335877990272,
c659ef04f9ec6734,2146049236300209280,
c6bc453a5a1a5af8,3402898740330292992,
d1e7e342a44ddcd5,2139515182294268416,
d267c7ad7bdb5dad,2146862320851965312,
d3d50515dc4c12e2,2930570195976214656,
d69b6a30552454db,4488700836793096320,
d8f74f272a4a7bb4,3026771656606309888,
da361ac2eb88453b,2930641694290604800,
de869154da8ca0ff,2931430078489330944,J0722-1839
e4cedc77594ebf8b,4488686989821570944,
f37afc764e9aaa98,2930291499840780800,
f6baa00403ec87ac,2930383691314646528,
fa118d5f997a64c4,3402621663406659968,
"""
GM = G.value * M_sun.value
RAD = R_sun.value


def system(rng, low, high):
    # Conditional on a geometrical eclipse. Reject Roche lobe overflow.
    for _ in range(1000):
        p = 60 * np.exp(rng.uniform(np.log(low), np.log(high)))
        m = rng.uniform(0.18, 0.75, 2)
        a = (GM * m.sum() * (p / (2 * np.pi)) ** 2) ** (1 / 3) / RAD
        q = m / m[::-1]
        lobe = 0.49 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + np.log1p(q ** (1 / 3)))
        radius = 0.0112 * np.sqrt((1.44 / m) ** (2 / 3) - (m / 1.44) ** (2 / 3))
        radius *= rng.uniform(1.0, np.where(m < 0.35, 1.9, 1.2))
        r = radius / a
        if np.all(r < 0.94 * lobe):
            break
    else:
        raise ValueError("No detached draw")
    impact = rng.uniform(0.0, 1.0)
    cs = impact * r.sum()
    temp = np.exp(rng.uniform(np.log(7000.0), np.log(38000.0), 2))
    chirp = m.prod() ** 0.6 / m.sum() ** 0.2
    pdot = -96 / 5 * (2 * np.pi) ** (8 / 3) * (GM * chirp / c.value**3 / p) ** (5 / 3)
    phase = rng.uniform()
    return dict(p=p, m=m, a=a, r=r, cs=cs, temp=temp, chirp=chirp, pdot=pdot, phase=phase)


def overlap(d, r, s):
    # Projected circular area of intersection of two stellar discs.
    core = np.pi * min(r, s) ** 2
    a = np.where(d <= abs(r - s), core, 0.0)
    part = (d > abs(r - s)) & (d < r + s)
    v = d[part]
    z = (v**2 + r**2 - s**2) / (2 * v)
    a[part] = (
        r * r * np.arccos(np.clip(z / r, -1, 1))
        + s * s * np.arccos(np.clip((v - z) / s, -1, 1))
        - v * np.sqrt(np.maximum(0, r * r - z * z))
    )
    return a


def modulation(model, t, dt, wl):
    # Uniform-brightness disks, approximate ellipsoidal response and beaming.
    # No signal-generation code is shared with the period detector.
    p, m, r, T, cs, a = [model[k] for k in ("p", "m", "r", "temp", "cs", "a")]
    seconds = t[..., None] * 86400 + np.asarray(dt)[..., None] * ((np.arange(15) + 0.5) / 15 - 0.5)
    phase = model["phase"] + seconds / p - 0.5 * model["pdot"] * (seconds / p) ** 2
    angle = phase * (2 * np.pi)
    d = np.hypot(np.sin(angle), np.cos(angle) * cs)
    disk = overlap(d, r[0], r[1])
    x = 1.438777e7 / np.asarray(wl)[..., None] / T
    intensity = 1 / np.expm1(x)
    light = intensity * np.pi * r**2
    total = light.sum(-1)
    block = np.where(np.cos(angle) > 0, intensity[..., 0, None], intensity[..., 1, None]) * disk
    ellip = (light * 1.4 * (m[::-1] / m) * r**3 * (1 - cs**2)).sum(-1)
    vel = np.array([1.0, -1.0]) * 2 * np.pi * (a * RAD / p) * m[::-1] / m.sum() * np.sqrt(1 - cs**2)
    beam = (light * vel / c.value * x / (1 - np.exp(-x))).sum(-1)
    y = (beam[..., None] * np.sin(angle) - ellip[..., None] * np.cos(2 * angle) - block) / total[
        ..., None
    ]
    return np.mean(y, axis=-1)


def inject_g(t, model):
    s = t.copy()
    baseline = np.nanmedian(s[1], axis=0)
    delta = modulation(model, t[0], 4.4, 625.0)
    s[1] += baseline[None, :] * delta
    return s


def shape(stamp, strict=True, detail=False, sign=1):
    t, f, e, flags = stamp
    good = np.isfinite(t + f + e) & (e > 0) & ((flags == 0) if strict else True)
    good &= (good.sum(axis=1) >= 5)[:, None]
    base = np.nanmedian(np.where(good, f, np.nan), axis=0)
    good &= np.isfinite(base) & (base > 0)
    y = np.where(good, sign * (1 - f / base), np.nan)
    err = np.where(good, e / base, np.nan)
    cd = np.arange(9)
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


def inspect_stamp(a):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        x = shape(a)
        for prefix, stamp in [("all_", shape(a, False)), ("bright_", shape(a, True, False, -1))]:
            x.update({prefix + k: v for k, v in stamp.items()})
    return x


def stamps(panel):
    CACHE.mkdir(exist_ok=True, parents=True)
    dest = CACHE / "panel.csv.gz"
    ids = ",".join(sorted(panel.source_id))
    if not dest.exists():
        args = dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY_CCD",
            ID=ids,
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            FORMAT="csv",
            VALID_DATA="false",
        )
        r = requests.post("https://gea.esac.esa.int/data-server/data", data=args, timeout=(30, 600))
        r.raise_for_status()
        assert r.content.startswith(b"solution_id")
        dest.write_bytes(gzip.compress(r.content))
    df = pd.read_csv(dest, dtype=str)
    tags = panel.set_index("source_id").tag.to_dict()
    for sid, block in df.groupby("source_id"):
        x = block.sort_values("transit_id")

        def unpack(k):
            return np.stack(
                [
                    np.fromstring(v[1:-1].replace("null", "nan"), sep=",")
                    if isinstance(v, str)
                    else np.full(12 if k == "phot_ccd_proc_flags" else 9, np.nan)
                    for v in x[k]
                ]
            )

        t = unpack("af_obs_time")
        f = unpack("af_flux")
        e = unpack("af_flux_error")
        flags = unpack("phot_ccd_proc_flags")[:, 1:10]
        good = np.isfinite(t + f + e) & (t > 1500) & (t < 4000) & (e > 0)
        ct = np.full_like(t, np.nan)
        ct[good] = Time(t[good] + 2455197.5, format="jd", scale="tcb").tdb.jd - BASE
        yield tags[sid], np.stack([ct, np.where(good, f, np.nan), np.where(good, e, np.nan), flags])


if __name__ == "__main__":
    panel = pd.read_csv(io.StringIO(TEST), dtype=str)
    data = dict(stamps(panel))
    assert len(data) == len(panel) == 50
    table = pd.DataFrame([dict(tag=k, **inspect_stamp(v)) for k, v in data.items()]).sort_values(
        "tag"
    )
    buf = table.to_csv(index=False, float_format="%.9g").encode()
    print("anonymous screen", hashlib.sha256(buf).hexdigest())
    (CACHE / "replay.csv").write_bytes(buf)
    r = table.merge(panel, validate="1:1")
    print(r.groupby(r.name.notna()).trigger.agg(["size", "sum"]))
    secondary = []
    for tag, stamp in data.items():
        copy = stamp.copy()
        copy[3][copy[3] == 128] = 0
        secondary.append(dict(tag=tag, **inspect_stamp(copy)))
    restored = panel.merge(pd.DataFrame(secondary), validate="1:1")
    print(
        "Including flag 128", restored.groupby(restored.name.notna()).trigger.agg(["size", "sum"])
    )
    # Additional replay on the 45 comparison series, deliberately
    # independent of the spherical edge template used for ASASSN-22gm.
    simulations = []
    for tag in r[r.name.isna()].tag:
        for lo, hi in [(5, 10), (10, 20), (20, 40), (40, 60)]:
            rng = np.random.default_rng([int(tag, 16), lo, 20261220])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                model = system(rng, lo, hi)
                trial = inject_g(data[tag], model)
                simulations.append(dict(tag=tag, low=lo, flag=shape(trial)["trigger"]))
    z = pd.DataFrame(simulations)
    z.to_csv(CACHE / "control_draws.csv", index=False)
    print(z.groupby("low").flag.agg(["sum", "size"]))
