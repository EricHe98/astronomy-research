from astropy.timeseries import LombScargle
from astropy.time import Time
import numpy as np


def clean(d):
    d = (
        d.query("g_n_obs>=5 and g_flux>0 and g_flux_error>0")
        .sort_values("g_obs_time")
        .copy()
    )
    t = Time(d.g_obs_time.values + 2455197.5, format="jd", scale="tcb").tdb.mjd
    y = d.g_flux.values / np.median(d.g_flux.values) - 1
    e = np.hypot(d.g_flux_error.values / np.median(d.g_flux.values), 0.002)
    ok = np.abs(y - np.median(y)) < 6 * np.maximum(1.4826 * np.median(abs(y)), e)
    return t[ok], y[ok], e[ok]


def at(t, y, e, p, epoch=57000):
    a = 2 * np.pi * (t - epoch) / p
    x = np.c_[a * 0 + 1, np.cos(a), np.sin(a)]
    w = 1 / e**2
    v = np.linalg.inv((x.T * w) @ x)
    u = v @ ((x.T * w) @ y)
    r = y - x @ u
    block = np.cumsum(np.r_[0, np.diff(t) > 1])
    z = np.array(
        [(x[i].T * w[i]) @ r[i] for b in np.unique(block) if (i := block == b).any()]
    )
    vn = v @ z.T @ z @ v * len(z) / (len(z) - 1)
    c = u[1:]
    amp = np.linalg.norm(c)
    se = max(np.sqrt(c @ g[1:, 1:] @ c) / amp for g in (v, vn))
    return [
        amp * 1000,
        se * 1000,
        np.arctan2(-c[1], -c[0]) / (2 * np.pi) % 1,
        np.sum(w * ((y - np.average(y, weights=w)) ** 2 - r**2)),
        c[0] * 1000,
        c[1] * 1000,
    ]


def scan(t, y, e, lo=0.05, hi=25):
    ls = LombScargle(t, y, e)
    f, z = ls.autopower(minimum_frequency=lo, maximum_frequency=hi, samples_per_peak=7)
    j = z.argmax()
    return 1 / f[j], z[j], ls.false_alarm_probability(max(z), maximum_frequency=hi)


def bands(t, y, e, p, ep=60000, h=1):
    a = 2 * np.pi * (t - ep) / p
    x = np.stack(
        [np.ones(len(t))]
        + [func(k * a) for k in range(1, h + 1) for func in (np.cos, np.sin)],
        axis=1,
    )
    w = 1 / e**2
    v = np.linalg.inv((x.T * w) @ x)
    u = v @ ((x.T * w) @ y)
    return np.sum(w * (y - x @ u) ** 2), u


def control():
    a = Time(
        [
            "2007-10-22T08:40",
            "2019-04-19T21:16",
            "2023-02-24T05:48",
            "2023-02-25T02:20",
            "2023-02-25T05:12",
            "2023-02-27T05:14",
            "2023-03-26T00:34",
        ],
        scale="utc",
    )
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.utils import iers

    iers.conf.auto_download = False
    t = (
        a.tdb
        + a.light_travel_time(
            SkyCoord(124.67, -31.17, unit="deg"),
            location=EarthLocation.from_geodetic(-70, -25, 2000),
        )
    ).mjd
    return (
        t,
        np.array([-27.0, 43.8, 47.9, 42.2, 42.6, -1.4, 1.6]),
        np.array([3.0, 15.0, 3.9, 3.0, 2.6, 2.6, 2.4]),
    ), (
        t,
        np.array([3.35, 5.54, 5.6, 5.14, 5.04, 3.27, 3.17]),
        np.array([0.1, 0.4, 0.1, 0.1, 0.1, 0.1, 0.1]),
    )
