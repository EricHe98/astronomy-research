"""Photometry forced at the target position in the Palomar alert archive."""

from obtain import CACHE
import numpy as np


def raw():
    import requests, csv

    p = CACHE / "alerce.csv"
    if not p.exists():
        sql = """SELECT oid, pid, mjd, fid, field, ra, dec, mag, e_mag, mag_corr, e_mag_corr,
        isdiffpos, corrected, dubious, procstatus, sciinpseeing, exptime, magnr, distnr,
        programid, magzpsci, clrcoeff, diffmaglim FROM ztf.forced_photometry
        WHERE oid in ('ZTF18abycutn','ZTF19acyodrd') AND mjd>61200 AND mjd<61403
        ORDER BY oid, mjd"""
        r = requests.get(
            "https://tap.alerce.online/tap/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
            timeout=90,
        )
        if not r.ok:
            print(r.text[:300])
        r.raise_for_status()
        p.write_bytes(r.content)
    return list(csv.DictReader(p.open(encoding="utf8")))


def reduce():
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy import units as u
    from astropy.utils import iers

    iers.conf.auto_download = False
    rows = raw()
    assert all(
        x["procstatus"] == "0" and x["field"] == "352" and x["programid"] == "1"
        for x in rows
    )
    col = lambda name: np.array([float(x[name]) if x[name] else np.nan for x in rows])
    mjd = col("mjd")
    site = EarthLocation.from_geodetic(-116.8598, 33.3573, 1706)
    time = (
        Time(mjd, format="mjd", scale="utc", location=site) + col("exptime") * u.s / 2
    )
    star = SkyCoord(52.14049, -12.32935, unit="deg")
    bt = (time.tdb + time.light_travel_time(star)).jd - 2457000
    alt = np.array([r["oid"] == "ZTF18abycutn" for r in rows])
    assert len(set(col("pid")[~alt])) == sum(~alt)
    return np.column_stack(
        [
            bt,
            np.floor(mjd),
            col("fid"),
            alt,
            col("sciinpseeing"),
            col("pid"),
            mjd,
            col("mag"),
            col("e_mag"),
            col("isdiffpos"),
            col("magnr"),
            col("mag_corr"),
            np.array([x["dubious"] == "True" for x in rows]),
            col("diffmaglim"),
            col("distnr"),
            col("ra"),
            col("dec"),
            col("e_mag_corr"),
            col("clrcoeff"),
        ]
    )


def measurement(a, alt=False, loose=False):
    t, n, b, c, s, pid, mjd, mag, err, sign, ref, corr, dubious = a.T[:13]
    y = 1 + sign * 10 ** (-0.4 * (mag - ref))
    ok = (c == alt) & np.isfinite(y)
    if not loose:
        ok &= (s <= 4) & (dubious == 0)
    for i in (1, 2, 3):
        middle = (b == i) & (t >= 4290) & (t < 4346) & ok
        y[b == i] = 100 * (y[b == i] / np.median(y[middle]) - 1)
    return np.where(ok, y, np.nan)
