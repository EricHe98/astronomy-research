"""Frozen waveform test, resolved comparison and curves for the figure."""

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests
from archive65 import (
    PAL,
    PER,
    SID,
    SkyCoord,
    Time,
    Z,
    bjd,
    get,
    phase,
    sector_data,
    sha,
)
from scipy.optimize import minimize_scalar
from scipy.stats import chi2


def stats(days, rng):
    d = np.array(days)
    denom = d[:, 1].sum()
    value = d[:, 0].sum() / denom
    error = (
        np.sqrt(((d[:, 0] - value * d[:, 1]) ** 2).sum()) / denom * np.sqrt(len(d) / (len(d) - 1))
    )
    draws = rng.choice([-1.0, 1.0], size=(32768, len(d))) @ d[:, 0]
    return dict(
        n_days=len(d),
        amplitude=value,
        day_error=error,
        exceed=int(np.sum(draws >= d[:, 0].sum())),
        positive_p=(1 + int(np.sum(draws >= d[:, 0].sum()))) / 32769,
    )


def tess():
    rng = np.random.default_rng(327592)
    total = []
    normal, rhs = [], []
    out = {}
    for k in [6, 7, 33, 87, 111]:
        status, pieces = sector_data(k)
        if pieces:
            days = []
            for t, dt, Q, res, frac in pieces:
                x = -frac * np.cos(phase(t) * 2 * np.pi) * np.sinc(dt / PER)
                x = x - Q @ (Q.T @ x)
                scale = np.mean(res**2)
                days.append([x @ res / scale, x @ x / scale])
                y = -frac * np.sin(phase(t) * 2 * np.pi) * np.sinc(dt / PER)
                X = np.column_stack([x, y - Q @ (Q.T @ y)])
                normal.append(X.T @ X / scale)
                rhs.append(X.T @ res / scale)
            status.update(stats(days, rng))
            total.extend(days)
        out[str(k)] = status
    out["joint"] = stats(total, rng)
    # Free timing of minimum light, with a day-cluster sandwich covariance.
    H = np.linalg.inv(np.sum(normal, axis=0))
    b = H @ np.sum(rhs, axis=0)
    scores = (np.array(rhs) - np.array(normal) @ b) @ H.T
    n = len(scores)
    cov = scores.T @ scores * n / (n - 1)
    grad = np.array([-b[1], b[0]]) / (b @ b) * PER / (2 * np.pi)
    estimates = np.array(
        [[out[str(k)][key] for key in ("amplitude", "day_error")] for k in (33, 87, 111)]
    )
    amp, err = estimates.T
    spread = np.sum(((amp - np.average(amp, weights=err**-2)) / err) ** 2)
    out["joint"].update(
        lag_min=np.arctan2(b[1], b[0]) * PER / (2 * np.pi),
        lag_se_min=np.sqrt(grad @ cov @ grad),
        sector_chi2=spread,
        sector_dof=2,
        sector_p=chi2.sf(spread, 2),
    )
    return out


def band(t, mag, err, rng):
    # Estimate signed amplitudes with independent offsets per light curve.
    t, mag, err = map(np.asarray, (t, mag, err))
    w = err**-2
    ph = phase(t)
    y = mag - np.average(mag, weights=w)
    x = np.cos(2 * np.pi * ph)
    x -= np.average(x, weights=w)
    day = np.floor(t)
    blocks = pd.DataFrame(dict(xy=x * y * w, xx=x**2 * w)).groupby(day).sum().values
    bins = []
    for k in range(16):
        ix = np.floor(((ph + 1 / 32) % 1) * 16) == k
        if not np.any(ix):
            continue
        grp = pd.DataFrame(dict(w=w[ix], y=w[ix] * y[ix])).groupby(day[ix]).sum()
        val = grp.y.sum() / grp.w.sum()
        se = np.sqrt(np.sum((grp.y - val * grp.w) ** 2)) / grp.w.sum()
        if len(grp) > 1:
            se *= np.sqrt(len(grp) / (len(grp) - 1))
        bins.append(dict(phase=k / 16, mag=val, days=len(grp), err=max(se, np.sum(w[ix]) ** -0.5)))

    def fit(p):
        th = phase(t, p) * 2 * np.pi
        X = np.column_stack((np.ones(len(t)), np.cos(th), np.sin(th)))
        b = np.linalg.lstsq(X / err[:, None], mag / err, rcond=None)[0]
        return dict(
            chi2=np.sum(((mag - X @ b) / err) ** 2),
            semi=np.hypot(*b[1:]),
            phase_shift=np.arctan2(b[2], b[1]) / 2 / np.pi,
        )

    peak = minimize_scalar(
        lambda p: fit(p)["chi2"],
        bounds=(187.249, 187.253),
        method="bounded",
        options={"xatol": 1e-10},
    )
    # Sensitivity to entire observing seasons, keeping a free phase per light curve.
    seasons = np.floor((t - 59000) / 365.25).astype(int)
    ptest = []
    for yr in np.unique(seasons):
        mask = seasons != yr
        if np.sum(mask) < 12:
            continue

        def cost(p):
            th = phase(t[mask], p) * 2 * np.pi
            X = np.column_stack((np.ones(len(th)), np.cos(th), np.sin(th)))
            z = mag[mask] / err[mask]
            A = X / err[mask, None]
            return np.sum((z - A @ np.linalg.lstsq(A, z, rcond=None)[0]) ** 2)

        ptest.append(
            minimize_scalar(
                cost, bounds=(187.249, 187.253), method="bounded", options={"xatol": 1.0e-10}
            ).x
        )
    return dict(
        N=len(t),
        mean_mag=float(np.average(mag, weights=w)),
        season_deletions=ptest,
        t_min=min(t),
        t_max=max(t),
        bins=bins,
        local_period=peak.x,
        fixed=fit(PER),
        vsx=fit(0.1300346 * 1440),
        west=fit(5.4674359 * 1440),
        double=fit(PER * 2),
        half=fit(PER / 2),
        **stats(blocks, rng),
    )


def main(red):
    rng = np.random.default_rng(17234)
    a = pd.read_csv(Z / "J0657_gaia.csv")
    g = pd.read_csv(Z / "J0657_gaia4.csv")
    assert (a.source_id == SID).all() and g.source_id.tolist() == [SID] and a.transit_id.is_unique
    t = Time(a.g_obs_time.to_numpy() + 55197.0, format="mjd", scale="tcb").tdb.mjd
    out = dict(
        Gaia=band(t, a.g_mag, np.hypot(1.085736 / a.g_flux_over_error, 0.006), rng),
        source=g.iloc[0][
            [
                "phot_g_mean_mag",
                "bp_rp",
                "ruwe",
                "parallax",
                "parallax_error",
                "phot_variable_best_class",
                "ipd_frac_multi_peak",
            ]
        ].to_dict(),
        TESS=tess(),
        ZTF={},
        hashes={f.name: sha(f) for f in (Z / "J0657_gaia.csv", Z / "J0657_gaia4.csv")},
    )
    ids = {
        "target": [
            411104100007125,
            1404111200012581,
            1404211200019678,
            411304100017681,
            411204100011640,
        ],
        "west": [
            411104100007126,
            1404111200012583,
            1404211200019682,
            411304100017688,
            411204100011642,
        ],
    }
    for label, arr in ids.items():
        ra, dec = (104.4979811, -5.08175495) if label == "target" else (104.49636, -5.08194)
        for oid in arr:
            if oid in red:
                data = red[oid]
            else:
                data = get(oid)
                out["hashes"][str(oid) + ".csv"] = sha(Z / f"{oid}.csv")
            q = data.query("catflags==0 and magerr>0").drop_duplicates("expid", keep=False)
            sep = (
                np.hypot((q.ra.median() - ra) * np.cos(np.deg2rad(dec)), q.dec.median() - dec)
                * 3600
            )
            assert sep < 0.5
            pos = SkyCoord(ra, dec, unit="deg")
            if oid in red:
                # Shift heliocentric MJD UTC to barycentric MJD TDB at this source.
                tt = from_helio(q.hmjd.to_numpy(), pos)
            else:
                tt = bjd(q.mjd + q.exptime / 172800.0, PAL, pos, "utc")
                # Cross-check time convention against light curves containing both clocks.
                dt = np.median(np.abs(from_helio(q.hjd.to_numpy() - 2400000.5, pos) - tt)) * 86400.0
                assert dt < 0.1, dt
            out["ZTF"][str(oid)] = dict(
                star=label,
                sep_arcsec=sep,
                raw=len(data),
                band=q.filtercode.iloc[0],
                **band(tt, q.mag, np.hypot(q.magerr, 0.01), rng),
            )
    return out


def red_file():
    f = Z / "ztf_000411_zr_c04_q1_dr24.parquet"
    if not f.exists():
        url = "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/0/field000411/" + f.name
        tmp = f.with_suffix(".part")
        with requests.get(url, stream=True, timeout=(20, 110)) as r:
            r.raise_for_status()
            with tmp.open("wb") as out:
                for chunk in r.iter_content(1024**2):
                    out.write(chunk)
        pq.ParquetFile(tmp)
        tmp.replace(f)
    return f


def from_helio(h, pos):
    from astropy.coordinates import get_body_barycentric

    t = Time(h, format="mjd", scale="utc").tdb
    return (
        t.mjd
        + get_body_barycentric("sun", t).xyz.value.T @ pos.cartesian.xyz.value * 499.004784 / 86400
    )


def run():
    red = {}
    f = red_file()
    ids = [411204100011640, 411204100011642]
    a = pq.read_table(f, filters=[("objectid", "in", ids)]).to_pandas()
    assert sorted(a.objectid) == ids
    for u in a.itertuples():
        assert u.filterid == 2 and u.rcid == 12 and u.fieldid == 411
        red[u.objectid] = pd.DataFrame(
            dict(
                hmjd=u.hmjd,
                expid=u.hmjd,
                mag=u.mag,
                magerr=u.magerr,
                catflags=u.catflags,
                filtercode="zr",
                ra=u.objra,
                dec=u.objdec,
            )
        )
    result = main(red)
    # A matched-exposure differential check on the two red series. Time stamps are
    # heliocentric for slightly different directions. Pair by nearest time within 2 s.
    x, y = [red[i].query("catflags==0 and magerr>0").sort_values("hmjd") for i in ids]
    u = pd.merge_asof(
        x, y, on="hmjd", direction="nearest", tolerance=2 / 86400, suffixes=("_a", "_b")
    ).dropna()
    assert u.expid_a.is_unique and u.expid_b.is_unique
    t = from_helio(u.hmjd.to_numpy(), SkyCoord(104.4979811, -5.08175495, unit="deg"))
    result["differential"] = band(
        t,
        u.mag_a - u.mag_b,
        np.sqrt(u.magerr_a**2 + u.magerr_b**2 + 0.02**2),
        np.random.default_rng(126),
    )
    result["hashes"][f.name] = sha(f)
    return result
