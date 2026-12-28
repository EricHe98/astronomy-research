"""Reduce the public ground catalogs, including every failed exposure."""

import hashlib
import json
import time

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

from lco import C, listing

ID = "3549471753507182592"
QUERY = """SELECT source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_rp_mean_mag,bp_rp FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',164.16055,-22.88080,0.16)) AND phot_g_mean_mag<20.5"""


def tap(q, p):
    if p.exists():
        return pd.read_csv(p, dtype={"source_id": str})
    base = "https://gea.esac.esa.int/tap-server/tap/"
    r = requests.post(
        base + "async",
        data={
            "REQUEST": "doQuery",
            "QUERY": q,
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
        },
        allow_redirects=False,
        timeout=60,
    )
    r.raise_for_status()
    url = r.headers["Location"]
    for _ in range(100):
        phase = requests.get(url + "/phase", timeout=30)
        phase.raise_for_status()
        if phase.text.strip() == "COMPLETED":
            break
        if phase.text.strip() in ("ERROR", "ABORTED"):
            raise ValueError(requests.get(url + "/error").text[:1800])
        time.sleep(2)
    else:
        raise TimeoutError()
    d = requests.get(url + "/results/result", timeout=120)
    d.raise_for_status()
    p.write_bytes(d.content)
    return pd.read_csv(p, dtype={"source_id": str})


def refs():
    x = tap(QUERY, C / "field80.csv")
    dist = np.hypot((x.ra - 164.16055) * 0.921, x.dec + 22.88080) * 3600
    keep = (dist < 275) & x.phot_rp_mean_mag.between(12, 15.5) & (x.bp_rp < 1.6)
    s = pd.concat([x[x.source_id == ID], x[keep].sort_values("phot_rp_mean_mag")])
    assert len(s) == 9 and len(s.source_id.unique()) == 9
    return s


def load(v, pos):
    key = v["id"]
    p = C / "cat80" / f"{key}.fits"
    blank = np.full((len(pos), 4), np.nan)
    if not p.exists():
        return "absent", blank, {}
    h = json.loads(p.with_suffix(".json").read_bytes())
    from datetime import datetime

    assert datetime.fromisoformat(h["DATE-OBS"]) == datetime.fromisoformat(
        v["observation_date"].rstrip("Z")
    )
    assert abs(v["exposure_time"] - h["EXPTIME"]) < 0.01
    if h["WCSERR"] != 0:
        return "wcs", blank, h
    if h["EXPTIME"] < 54 or h["EXPTIME"] > 66:
        return "duration", blank, h
    with fits.open(p, memmap=False) as hdu:
        d = hdu["CAT"].data
        if d is None or not len(d):
            return "empty", blank, h
        # J2017.5 plus proper motion. Annual parallax is <0.03 arcsec here.
        year = int(h["DATE-OBS"][:4]) + (int(h["DATE-OBS"][5:7]) - 0.5) / 12
        ra, dec, x, y = pos.T
        delta = (year - 2017.5) / 3.6e6
        sc = np.cos(np.deg2rad(dec))
        dist = (
            np.hypot(
                (d["ra"][None, :] - ra[:, None]) * sc[:, None] - x[:, None] * delta,
                d["dec"][None, :] - dec[:, None] - y[:, None] * delta,
            )
            * 3600
        )
        dist = np.where(np.isfinite(dist), dist, np.inf)
        star = d[dist.argmin(axis=1)]
        ok = (
            (dist.min(axis=1) <= 2)
            & (star["flag"] == 0)
            & (star["peak"] < 0.85 * float(h["SATURATE"]))
        )
        for j, ap in enumerate([6, 4]):
            flux, err = star[f"fluxaper{ap}"], star[f"fluxerr{ap}"]
            good = ok & (flux > 0) & (err > 0) & (flux >= 8 * err)
            blank[good, 2 * j] = flux[good]
            blank[good, 2 * j + 1] = err[good]
        return "measured", blank, h


def times(rows, sites):
    iers.conf.auto_download = False
    phot = SkyCoord(164.160548, -22.880796, unit="deg")
    out = np.empty(len(rows))
    site = np.array([v["site_id"] for v in rows])
    for k in np.unique(site):
        idx = np.flatnonzero(site == k)
        loc = EarthLocation.from_geodetic(*sites[k])
        t = Time(
            [rows[i]["observation_date"].rstrip("Z") for i in idx],
            format="isot",
            scale="utc",
            location=loc,
        )
        from astropy.time import TimeDelta

        t += TimeDelta([rows[i]["exposure_time"] / 2 for i in idx], format="sec")
        out[idx] = (t.tdb + t.light_travel_time(phot)).jd - 2459000
    return out


def build():
    from collections import Counter

    rows = listing()
    stars = refs()
    pos = stars[["ra", "dec", "pmra", "pmdec"]].to_numpy()
    results = []
    status = []
    sites = {}
    sha = hashlib.sha256()
    from functools import partial
    from multiprocessing import Pool

    with Pool(4) as pool:
        measured = pool.map(partial(load, pos=pos), rows, chunksize=50)
    for n, (v, (state, a, h)) in enumerate(zip(rows, measured, strict=True)):
        if h:
            sites.setdefault(
                v["site_id"], [h[k] for k in ["LONGITUD", "LATITUDE", "HEIGHT"]]
            )
            sha.update(bytes.fromhex(h["sha"]))
        status.append(state)
        results.append(a)
        if n % 1000 == 999:
            print(n + 1, Counter(status), flush=True)
    print(Counter(status))
    assert not status.count("absent")
    # Named by frame ID. Preserve time, grouping and two matched apertures.
    np.savez_compressed(
        "sinistro.npz",
        t=times(rows, sites),
        status=status,
        id=[v["id"] for v in rows],
        day=[v["observation_day"] for v in rows],
        camera=[v["instrument_id"] for v in rows],
        site=[v["site_id"] for v in rows],
        exp=np.array([v["exposure_time"] for v in rows]),
        phot=np.array(results, dtype=np.float32),
        sources=stars.source_id.to_numpy(dtype=np.int64),
        sha=sha.hexdigest(),
    )


if __name__ == "__main__":
    build()
