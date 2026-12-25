"""Photometric challenge, fixed clocks from spectra. Brightness in magnitudes."""

import sys

import numpy as np
import pandas as pd
from archive import P
from astropy.coordinates import SkyCoord
from astropy.timeseries import LombScargle
from follow import NAMES, Z
from orbits import PAL, bjd
from scipy.linalg import qr

PER = {
    "J0831": [85.67883, 85.679271, 62.568, 62.64, 19.50399, 80.85404, 91.11603, 85.77912, 19.18382],
    "J0657": [34.568307, 211.112702, 18.22743, 217.06246, 188.54469, 166.64846],
}


def analyze(name, source, t, mag, error, labels):
    groups, grp = np.unique(labels, return_inverse=True)
    X = np.eye(len(groups))[grp]
    dt = t - 59276.0
    shifts = np.unique(np.floor(t), return_inverse=True)[1]
    w = 1 / np.hypot(error, 0.005)
    Q = qr(w[:, None] * X, mode="economic")[0]

    def detrend(d):
        return d - Q @ (Q.T @ d)

    y = detrend(w * mag)
    n = shifts.max() + 1
    print(name, source, len(y), n, "days; residual scatter (mag)", np.std(y / w))
    rng = np.random.default_rng(11038)
    signs = rng.choice([-1.0, 1.0], size=(16384, n))
    result = []
    for period in PER[name]:
        for mult in [1, 2]:
            freq = 1440.0 * mult / period
            arg = 2 * np.pi * dt * freq
            A = detrend(w[:, None] * np.stack((np.sin(arg), np.cos(arg)), axis=1))
            R = np.linalg.inv(A.T @ A) @ A.T
            coef = R @ y
            blocks = np.array([np.bincount(shifts, weights=row * y) for row in R])
            draws = signs @ blocks.T
            amp = np.linalg.norm(coef)
            sim = np.linalg.norm(draws, axis=1)
            p = (1 + np.sum(sim >= amp)) / (1 + len(sim))
            # Trial phase and recovery measure within each held-out light curve.
            phi = rng.uniform(0, 2 * np.pi, len(sim))
            phase = np.stack((np.cos(phi), np.sin(phi)), axis=1)
            proj = (draws * phase).sum(1)
            threshold = np.quantile(sim, 0.99)
            need = -proj + np.sqrt(np.maximum(0, proj**2 + threshold**2 - sim**2))
            result.append(
                dict(
                    period=period,
                    mult=mult,
                    amp=amp,
                    prob=p,
                    noise99=threshold,
                    amp90=np.quantile(need, 0.9),
                )
            )
    output = pd.DataFrame(result)
    print(output.round(6).to_string(index=False))
    output.to_csv(Z / (name + "_" + source + "_test.csv"), index=False, lineterminator="\n")
    ls = LombScargle(t, y / w, 1 / w, fit_mean=True)
    freq, power = ls.autopower(
        minimum_frequency=0.1, maximum_frequency=160.0, samples_per_peak=5, method="fast"
    )
    ix = np.where((power[1:-1] > power[:-2]) & (power[1:-1] > power[2:]))[0] + 1
    ix = ix[np.argsort(-power[ix])[:10]]
    print("Exploratory periods", 1440 / freq[ix], "power", power[ix][:3])
    record = dict(
        raw_used=int(len(y)),
        days=int(n),
        scatter_mag=np.std(y / w),
        trials=output.to_dict("records"),
        exploratory_min=(1440 / freq[ix]).tolist(),
        power=power[ix].tolist(),
    )
    if name == "J0831":
        # Secondary phase test. Define zero at maximum receding velocity.
        from orbits import estimate, observations

        z = estimate(observations(3076962575704962176, "raw"), 85.679271)
        rng = np.random.default_rng(126)
        draws = rng.multivariate_normal(np.r_[z["coef"], z["P"]], z["cov"], 2048)

        def fixed(c, s, p):
            phi = 2 * np.pi * dt * 1440 / p - np.arctan2(s, c)
            X = detrend(w[:, None] * np.column_stack((np.cos(phi), -np.cos(2 * phi))))
            return np.linalg.solve(X.T @ X, X.T)

        R = fixed(*z["coef"][:2], z["P"])
        a = R @ y
        blocks = np.array([np.bincount(shifts, weights=row * y) for row in R])
        noise = signs @ blocks.T
        dist = [fixed(row[0], row[1], row[-1]) @ y for row in draws]
        record["phase_test"] = dict(
            beaming_tide=a.tolist(),
            two_sided_p=((1 + (abs(noise) >= abs(a)).sum(0)) / (1 + len(noise))).tolist(),
            conditional_16_50_84=np.quantile(dist, [0.16, 0.50, 0.84], axis=0).tolist(),
        )
        print("signed beaming/ellipsoidal check", record["phase_test"])
    import json

    (Z / (name + "_" + source + "_test.json")).write_text(
        json.dumps(record, indent=2, allow_nan=False), encoding="utf8"
    )
    return output


def ztf(key):
    name = NAMES[key]
    pos = pd.read_parquet(P / "sample.parquet").query("source_id==@key").iloc[0]
    a = pd.read_csv(Z / (name + "_ztf.csv"))
    x = a[(a.catflags == 0) & np.isfinite(a.mag + a.magerr) & (a.magerr > 0)].copy()
    x = x[x.groupby("oid").oid.transform("size") >= 15]
    x = x.drop_duplicates(["expid", "filtercode"], keep=False)
    print(name, "raw", len(a), "clean", len(x))
    if len(x) < 30:
        return
    t = bjd(x.mjd, PAL, SkyCoord(pos.ra, pos.dec, unit="deg"), "utc")
    return analyze(name, "ztf", t, x.mag.to_numpy(), x.magerr.to_numpy(), x.oid.to_numpy())


def gaia(key):
    from astropy.time import Time

    name = NAMES[key]
    a = pd.read_csv(Z / (name + "_gaia.csv"))
    assert (a.source_id == key).all()
    x = a[
        np.isfinite(a.g_mag + a.g_obs_time + a.g_flux_over_error)
        & (a.g_n_obs >= 4)
        & (a.g_flux_over_error > 0)
    ]
    t = Time(55197.0 + x.g_obs_time.to_numpy(), format="mjd", scale="tcb").tdb.mjd
    return analyze(
        name,
        "gaia",
        t,
        x.g_mag.to_numpy(),
        1.0857362 / x.g_flux_over_error.to_numpy(),
        np.zeros(len(x)),
    )


if __name__ == "__main__":
    for key, name in NAMES.items():
        if "gaia" in sys.argv and (Z / (name + "_gaia.csv")).is_file():
            gaia(key)
        if "ztf" in sys.argv and (Z / (name + "_ztf.csv")).is_file():
            ztf(key)
