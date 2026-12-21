"""Fixed exposure-integrated prediction and all validation tests."""

import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scipy.special import ndtr

from archive import DAY, DEC, HERE, RA, P, gaia, ground, southern
from clock import distances, seal

iers.conf.auto_download = False
V = np.array(seal["gauss"])
COV = [np.array(v) for v in seal["covariances"]]
SHAPE = np.array(seal["shape"])


def eph(v):
    assert np.array_equal(v, V)
    return tuple(seal["epoch"])


def projection(t):
    epoch, p, dp = eph(V)
    x = (t - epoch) / p
    a = np.column_stack([np.ones(len(t)), x * 1.0e-5, 0.5 * x * x * p * 1.0e-12])
    error = np.maximum.reduce([np.sum((a @ m) * a, 1) for m in COV])
    spread = abs(a @ SHAPE.T).max(1)
    return np.sqrt(error + spread**2)


def fraction(t, duration, shift=0.0, blur=True, v=V):
    d, k = distances(t, *eph(v))
    step = eph(v)[1]
    d = (d - shift + 0.5 * step) % step - 0.5 * step
    sigma = np.hypot(v[6], projection(t) if blur else 0.0)
    area = np.sqrt(2 * np.pi) * v[3] * v[6]
    out = np.zeros_like(d)
    for pos in [d - step, d, d + step]:
        out += ndtr((pos + 0.5 * duration) / sigma) - ndtr((pos - 0.5 * duration) / sigma)
    return out * area / duration / (1.0 - v[5])


def reserve():
    z, y = gaia()
    allrows = []
    for b, j, s in [("sm", 0, z), ("bp", 10, y), ("rp", 11, y)]:
        flags = np.array([int(x[1:-1].split(",")[j]) for x in s.phot_ccd_proc_flags])
        bad = flags & (0xFFFF ^ (128 if b == "sm" else 0x1E80))
        t, v, e = [
            s[b + "_" + k].astype(float).to_numpy() for k in ["obs_time", "flux", "flux_error"]
        ]
        ok = (bad == 0) & np.isfinite(t + v + e) & (e > 0) & (t > 1500) & (t < 4000)
        val = v[ok]
        norm = np.median(val)
        f = val / norm
        err = np.hypot(np.maximum(e[ok] / norm, 1.4826 * np.median(abs(f - 1))), 0.035)
        t = (Time(t[ok] + 2455197.5, format="jd", scale="tcb").tdb.jd - 2459000.5) * DAY
        s = pd.DataFrame(
            dict(
                visit=np.flatnonzero(ok),
                t=t,
                dt=2.85 if b == "sm" else 4.42,
                band=b,
                flags=flags[ok],
                loss=1 - f,
                error=err,
            )
        )
        allrows.append(s)
    q = pd.concat(allrows, ignore_index=True).sort_values("t").reset_index(drop=True)
    q["campaign"] = np.cumsum(np.r_[True, np.diff(q.t) > 5.0 * DAY])
    q["d"], q["k"] = distances(q.t.to_numpy(), *eph(V))
    q["pred"] = fraction(q.t.to_numpy(), q.dt.to_numpy())
    q["sd_time"] = projection(q.t.to_numpy())
    return q


def test(q, group="campaign", run=True):
    if not len(q):
        return {}
    w = q.error.to_numpy() ** -2
    label = pd.factorize(q.band)[0]

    def center(x):
        means = np.bincount(label, w * x) / np.bincount(label, w)
        return x - means[label]

    x = center(q.pred.to_numpy())
    y = center(q.loss.to_numpy())
    xx = np.dot(w * x, x)
    xy = np.dot(w * x, y)
    if xx <= 1.0e-10:
        return dict(n=len(q), power=0)
    b = xy / xx
    groups = q[group].unique()
    jack = []
    for j in groups:
        if not run:
            break
        one = test(q[q[group] != j], group, False)
        if "beta" in one:
            jack.append(one["beta"])
    err = np.std(jack) * np.sqrt(len(jack) - 1) if len(jack) > 1 else np.nan
    chi = np.sum(w * (y - x * b) ** 2)
    s = max(1.0, np.sqrt(chi / max(1, len(q) - len(np.unique(label)) - 1))) / np.sqrt(xx)
    return dict(
        n=len(q),
        groups=len(groups),
        pred10=sum(q.pred > 0.1),
        power=np.sqrt(xx),
        beta=b,
        nominal=s,
        jack=err,
        z=b / max(s, err),
        gain=2 * xy - xx,
        free=xy * b,
        min_beta=min(jack, default=np.nan),
        max_beta=max(jack, default=np.nan),
    )


def shifted(q, group="campaign", reps=8192):
    rng = np.random.default_rng(20261221)
    # A different phase offset per visit group. BP, RP and SM stay together.
    i = pd.factorize(q[group])[0]
    t = q.t.to_numpy()
    dt = q.dt.to_numpy()
    p = eph(V)[1]
    w = 1.0 / q.error.to_numpy() ** 2
    y = q.loss.to_numpy()
    index = pd.factorize(q.band)[0]
    keys = [index == j for j in np.unique(index)]
    stat = []
    for j in range(0, reps, 128):
        offsets = rng.uniform(-p / 2, p / 2, (128, i.max() + 1))[:, i]
        if not j:
            offsets[0] = 0.0
        x = fraction(t, dt, offsets)
        for key in keys:
            x[:, key] -= ((x[:, key] @ w[key]) / sum(w[key]))[:, None]
        stat.extend(2 * x @ (w * y) - (x * x) @ w)
    v = np.array(stat)
    print(
        "fixed gain",
        round(v[0], 3),
        "scrambles at least this good",
        sum(v[1:] >= v[0]),
        len(v) - 1,
        "quantiles",
        np.quantile(v[1:], [0.5, 0.95, 0.999, 1]).round(2),
    )


def readtable(name):
    return pd.read_csv(P / (name + ".csv"), low_memory=False)


def catalogs(sky, ap):
    if sky:
        rename = dict(
            image_id="exposure", mag_psf="mag", e_mag_psf="err", object_id="id", ccd="ccdnum"
        )
        q = readtable("sky").rename(columns=rename)
        u = readtable("skycontrol").rename(columns=rename)
        date = readtable("skydate").rename(
            columns=dict(date="mjd", exp_time="exptime", image_id="exposure")
        )
        site = EarthLocation.from_geodetic(149.066, -31.274, 1165.0)
        ok = q.imaflags.eq(0)
        u = u[u.imaflags.eq(0)]
    else:
        rename = {"objectid": "id", "mag_" + ap: "mag", "magerr_" + ap: "err"}
        q = readtable("nsc").rename(columns=rename)
        u = readtable("neighbor").rename(columns=rename)
        date = readtable("dates")
        assert set(date[date.exposure.isin(q.exposure)].instrument) == {"c4d"}
        assert set(q.exposure) <= set(date.exposure)
        site = EarthLocation.from_geodetic(-70.815, -30.165, 2200.0)
        ok = q["flags"].ge(0)
        print(
            "DATES",
            np.max(
                abs(
                    Time(date.dateobs.to_list(), format="isot", scale="utc").mjd
                    - date.mjd.to_numpy()
                )
            )
            * 86400,
            flush=True,
        )
    assert not q.duplicated("exposure").any()
    q["usable"] = ok & (q["flags"] < 4) & q.err.between(0.0001, 0.2) & q.mag.between(14, 24)
    u = u[
        (~u.id.isin(q.id))
        & u.exposure.isin(q.exposure)
        & u["flags"].lt(4)
        & u.err.between(0.0001, 0.1 if sky else 0.045)
        & u.mag.between(14.0, 22.0)
    ].copy()
    key = ["filter", "id"]
    u = u.drop_duplicates(["id", "exposure"])
    u = u[u.groupby(key).mag.transform("size") >= 2].copy()
    u["adjusted"] = u.mag
    for i in range(6):
        u["diff"] = u.mag - u.groupby(key).adjusted.transform("median")
        u["zp"] = u.groupby("exposure")["diff"].transform("median")
        u["adjusted"] = u.mag - u.zp
    u["abserr"] = abs(u["diff"] - u.zp)
    stats = u.groupby("exposure").agg(
        zp=("zp", "median"), mad=("abserr", "median"), controls=("id", "size")
    )
    q = q.merge(stats, on="exposure", how="left").drop(columns=["mjd"], errors="ignore")
    q = (
        q.copy()
        .merge(date[["exposure", "mjd", "exptime"]], on="exposure", how="left", validate="1:1")
        .sort_values("mjd")
    )
    q["raw"] = q.mag
    q["mag"] = q.mag - q.zp.fillna(0)
    q["error"] = np.hypot(q.err, np.maximum(0.01, q.mad.fillna(0.08) * 1.4826))
    t = Time(
        q.mjd.to_numpy() + 0.5 * q.exptime.to_numpy() / DAY,
        format="mjd",
        scale="utc",
        location=site,
    )
    q["t"] = ((t.tdb + t.light_travel_time(SkyCoord(RA, DEC, unit="deg"))).jd - 2459000.5) * DAY
    q["campaign"] = (q.mjd - (0.0 if sky else 0.5)).astype(int)
    q["dt"] = q.exptime
    q["band"] = ("SM-" if sky else "DECam-") + q["filter"]
    q["d"], q["k"] = distances(q.t.to_numpy(), *eph(V))
    q["pred"] = fraction(q.t.to_numpy(), q.dt.to_numpy())
    q["loss"] = (q.mag - q.groupby("band").mag.transform("median")) * np.log(10) / 2.5
    q["error"] *= np.log(10) / 2.5
    # Use log flux throughout. Predictions are shown both as a fractional
    # and a log loss to make the small difference explicit.
    q = q.copy()
    q["fraction"] = q.pred
    q["pred"] = -np.log1p(-q.pred)
    return q


def randomized_decam(q, reps=32768):
    # Use one phase per night for all filters. The primary model has no
    # fitted amplitude. Compare on the same magnitude scale as the fit.
    rng = np.random.default_rng(20261221)
    group = pd.factorize(q.campaign)[0]
    w = q.error.to_numpy() ** -2
    y = q.loss.to_numpy()
    t = q.t.to_numpy()
    dt = q.dt.to_numpy()
    step = seal["epoch"][1]
    keys = [q.band.eq(b).to_numpy() for b in q.band.unique()]
    loss = []
    for _ in range(reps // 512):
        s = rng.uniform(-0.5 * step, 0.5 * step, (512, group.max() + 1))[:, group]
        x = -np.log1p(-fraction(t, dt, s))
        for k in keys:
            x[:, k] -= ((x[:, k] @ w[k]) / w[k].sum())[:, None]
        loss.extend(2 * x @ (w * y) - (x * x) @ w)
    return np.array(loss)


def run():
    from screen import events

    ids = events()[1]
    rows = {}
    q = reserve()
    q.to_csv(P / "extra.csv", index=False)
    for label, u in [
        ("Gaia-all", q),
        ("colors", q[q.band != "sm"]),
        ("without-seeds", q[~q.visit.isin(ids)]),
        ("SM-no-seeds", q[(q.band == "sm") & ~q.visit.isin(ids)]),
        ("no-bit7", q[(q["flags"] & 128) == 0]),
        ("colors-no-bit7", q[(q.band != "sm") & ((q["flags"] & 128) == 0)]),
        *list(q.groupby("band")),
    ]:
        rows[label] = test(u)
    for label, u in [("All", q), ("SM", q[q.band == "sm"])]:
        print(label, flush=True)
        shifted(u)
    ground()
    southern()
    for sky, ap in [
        (True, "psf"),
        (False, "aper2"),
        (False, "aper1"),
        (False, "aper4"),
        (False, "auto"),
    ]:
        z = catalogs(sky, ap)
        good = z[z.usable]
        if sky:
            assert len(z) == 7
            rows["SkyMapper-all"] = test(z)
        else:
            assert len(z) == len(good) == 23
        rows[ap] = test(good)
        if ap != "aper2":
            continue
        z.to_csv(P / "decam.csv", index=False)
        a = randomized_decam(good)
        print(
            "DECam phase controls",
            np.sum(a >= rows[ap]["gain"]),
            len(a),
            np.quantile(a, [0.5, 0.95, 0.999, 1.0]),
        )
        for k, v in good.groupby("band"):
            rows[k] = test(v)
        same = good.copy()
        same["band"] = same.band + "_" + same.campaign.astype(str)
        rows["same-night"] = test(same)
        for g in good.campaign.unique():
            rows["omit" + str(g)] = test(good[good.campaign != g])
    data = pd.DataFrame(rows).T.rename_axis("test").reset_index()
    # When no eclipse is meaningfully sampled the slope is undefined
    # for practical purposes, even if Gaussian tails are nonzero.
    data.loc[data.power < 0.1, ["beta", "nominal", "jack", "z", "free", "min_beta", "max_beta"]] = (
        np.nan
    )
    data.to_csv(HERE / "checks.csv", index=False, float_format="%.8g", lineterminator="\n")
    print(data.round(3).to_string(index=False))


if __name__ == "__main__":
    run()
