"""Test epoch radial velocities without refitting orbital phase."""

import numpy as np
from astropy.time import Time
from dynamics import predict
from calibrate import shift


def series(f):
    t = (
        Time(2455197.5, f.obs_time_rv.to_numpy(), format="jd", scale="tcb").tdb.jd
        - 2400000
    )
    return np.c_[
        t,
        f.radial_velocity,
        f.radial_velocity_error,
        f.rv_validity_flag.astype(int),
        f.outlier_status,
        f.rv_assumed_sb2.astype(float),
    ][t.argsort()]


def covariance(v, x, floor=5, cut=False):
    y = v[:, 1]
    ok = np.isfinite(y + v[:, 2]) & (v[:, 2] > 0) & (v[:, 3] == 1)
    if cut:
        ok &= v[:, 4] == 0
    if sum(ok) < 4:
        return np.full(8, np.nan)
    w = 1 / (v[ok, 2] ** 2 + floor**2)
    y = y[ok]
    x = x[ok]
    t = v[ok, 0]
    g = np.unique(np.floor(t / 90), return_inverse=True)[1].ravel()
    x0 = x - np.average(x, weights=w)
    y0 = y - np.average(y, weights=w)
    s = w * x0 / (x0 @ (w * x0))
    beta = s @ y0
    r = y0 - beta * x0
    jack = []
    for j in np.unique(g):
        sub = g != j
        a = x[sub] - np.average(x[sub], weights=w[sub])
        jack.append((w[sub] * a) @ y[sub] / (a @ (w[sub] * a)))
    sigma = max(1 / np.sqrt(x0 @ (w * x0)), np.std(jack) * np.sqrt(len(jack) - 1))
    return np.array(
        [
            len(x),
            len(jack),
            beta,
            sigma,
            np.sum(w * y0**2),
            np.sum(w * r**2),
            np.sum(w * (y0 - x0) ** 2),
            np.average(y - beta * x, weights=w),
        ]
    )


def projections(k, rv, ast, coef):
    t = np.r_[rv[:, 0], ast[:, 0]]
    states = predict(k, end=t.max() + 5, sample=t - shift(t, k, coef))
    n = len(rv)
    return states[:n, :2], states[n:, 2:]


def apogee():
    """VizieR DR17 visit table. Preserve visit keys and both RV conventions."""
    from obtain import CACHE
    import requests
    import io
    import pandas as pd
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.utils import iers
    from obtain import POS

    iers.conf.auto_download = False
    k = 5731312
    fn = CACHE / "apo.tsv"
    if not fn.exists():
        r = requests.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "III/286/allvis",
                "-c": "298.25181846 +40.90357747",
                "-c.rs": 4,
                "-out.max": 500,
            },
            timeout=90,
        )
        r.raise_for_status()
        assert b"2M19530043+4054127" in r.content
        fn.write_bytes(r.content)
    rows = [
        x
        for x in fn.read_text(encoding="utf8").splitlines()
        if x.startswith("APOGEE\t") or x.strip().startswith("2M19530043+4054127")
    ]
    d = pd.read_csv(io.StringIO("\n".join(rows)), sep="\t").sort_values("JD")
    assert (
        len(d) == 19
        and d.Visit.is_unique
        and set(d.APOGEE.str.strip()) == {"2M19530043+4054127"}
    )
    np.testing.assert_allclose(d.RV + d.BC, d.VHelio, atol=0.001)
    site = EarthLocation.from_geodetic(-105.8203, 32.7803, 2788)
    t = Time(d.JD.to_numpy(), format="jd", scale="utc", location=site)
    star = SkyCoord(*POS[k], unit="deg")
    bjd = (t.tdb + t.light_travel_time(star)).jd - 2400000
    return (
        d.Visit.str.strip().to_numpy(str),
        np.c_[
            bjd,
            d.VHelio,
            d.e_RV,
            np.ones(len(d)),
            d.SFlag,
            d.FlRV,
            d.Ncomp,
            d.JD,
            d.RV,
            d.BC,
        ],
    )


def bridge(visit, coef):
    t = visit[:, 0]
    k = 5731312
    return predict(k, end=t.max() + 5, sample=t - shift(t, k, coef))[:, :2]


def apotest(visit, x):
    fit = covariance(visit, x.sum(axis=1))
    print("APOGEE scale, gamma and chi2", fit.round(4))
    ok = visit[:, 4] == 0
    print(
        "starflag=0, descriptive slope only",
        sum(ok),
        np.polyfit(x[ok, 0], visit[ok, 1] - x[ok, 1], 1)[0],
    )
    assert (visit[:, 5] == 0).all()
    print("component counts", np.unique(visit[:, 6], return_counts=True))

    def solve(mask):
        m = np.c_[np.ones(len(x)), x][mask]
        y = visit[mask, 1]
        b = np.linalg.lstsq(m, y, rcond=None)[0]
        return np.r_[b, np.mean((y - m @ b) ** 2) ** 0.5]

    t = visit[:, 0] // 90
    full = solve(t > 0)
    jack = np.array([solve(t != v) for v in np.unique(t)])
    print(
        "offset, inner/outer scales and RMS",
        full.round(3),
        "jackknife",
        (jack.std(axis=0) * np.sqrt(len(jack) - 1)).round(3),
    )
    for y in (x[:, 0], x.sum(axis=1)):
        r = visit[:, 1] - y
        print("fixed-scale RMS", np.std(r).round(4))
    return fit, full
