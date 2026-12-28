"""Archive layer. No held-out L1b frame is requested by the default path."""

import gzip
import io
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from obtain import TARGET, C

iers.conf.auto_download = False
IRSA = "https://irsa.ipac.caltech.edu/"
POS = {"CC": (183.02445, 22.53298), "ayj": next(iter(TARGET.values()))}
ROOT = C / "neo"


def read(url, dst, params, image=False):
    if not dst.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        for i in range(4):
            try:
                r = requests.get(url, params=params, timeout=(12, 70))
                r.raise_for_status()
                payload = (
                    gzip.decompress(r.content) if r.content.startswith(b"\x1f\x8b") else r.content
                )
                if image:
                    with fits.open(io.BytesIO(payload)) as f:
                        assert f[0].data.shape[0] > 0
                else:
                    assert b"," in r.content[:200] and b"<html" not in r.content[:200]
                dst.write_bytes(payload)
                break
            except Exception as exc:
                if (
                    image
                    and "neowiser/" in url
                    and i == 0
                    and isinstance(exc, requests.RequestException)
                ):
                    raise
                if i == 3:
                    raise
                time.sleep(2 + i)
    if not image:
        return pd.read_csv(dst)


def tap(q, dst):
    return read(
        IRSA + "TAP/sync",
        ROOT / dst,
        {"QUERY": q, "FORMAT": "csv", "LANG": "ADQL", "REQUEST": "doQuery"},
    )


def cone(key, r):
    ra, dec = POS[key]
    return f"1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{dec},{r}))"


def inventory(key):
    dest = C / "neowiser-inventory.csv" if key == "ayj" else ROOT / "CC.csv"
    d = read(
        IRSA + "ibe/search/wise/neowiser/p1bm_frm",
        dest,
        {"POS": ",".join(map(str, POS[key])), "INTERSECT": "CENTER", "ct": "csv"},
    )
    assert not d.duplicated(["scan_id", "frame_num", "band"]).any()
    d["train"] = (d.mjd_obs >= 58119) & (d.mjd_obs < 59580)
    return d.sort_values(["mjd_obs", "band"]).reset_index(drop=True)


def field(key):
    return tap(
        "select source_name,ra,dec,w1mpro,w2mpro from catwise_2020 where " + cone(key, 0.15),
        key + "-field.csv",
    )


def bary(t, key):
    utc = Time(
        np.asarray(t) + 0.57 / 86400,
        format="mjd",
        scale="utc",
        location=EarthLocation.from_geocentric(0, 0, 0, unit="m"),
    )
    return (utc.tdb + utc.light_travel_time(SkyCoord(*POS[key], unit="deg"))).mjd


def path(key, row):
    return ROOT / key / f"{row.scan_id}{row.frame_num:03d}-w{row.band}-int-1b.fits"


def get(key, row):
    dest = path(key, row)
    url = (
        IRSA
        + "ibe/data/wise/neowiser/p1bm_frm/"
        + f"{row.scangrp}/{row.scan_id}/{row.frame_num:03d}/{dest.name}"
    )
    if row.mjd_obs < 56000:
        release = "allsky/4band_p1bm_frm" if row.image_set == 4 else "postcryo/2band_p1bm_frm"
        url = url.replace("neowiser/p1bm_frm", release)
        try:
            read(url, dest, {"center": ",".join(map(str, POS[key])), "size": 0.20}, True)
        except requests.RequestException:
            read(url.replace(release, "merge/merge_p1bm_frm"), dest, {}, True)
        return dest
    try:
        read(url, dest, {"center": ",".join(map(str, POS[key])), "size": 0.20}, True)
    except (requests.RequestException, OSError):
        import warnings

        from astropy.nddata import Cutout2D
        from astropy.wcs import WCS

        src = url.replace(
            IRSA + "ibe/data/wise/neowiser/",
            "https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/images/",
        )
        for i in range(4):
            try:
                r = requests.get(src, timeout=(15, 90))
                r.raise_for_status()
                with fits.open(io.BytesIO(r.content)) as file, warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    h = file[0].header
                    w = WCS(h)
                    a = Cutout2D(
                        file[0].data,
                        w.all_world2pix([POS[key]], 0)[0],
                        (263, 263),
                        wcs=w,
                        mode="trim",
                    )
                    h.update(a.wcs.to_header(relax=True))
                    fits.writeto(dest, a.data, h, overwrite=True)
                break
            except (requests.RequestException, OSError):
                if i == 3:
                    raise
                time.sleep(i + 2)
    return dest


def frames(key, reserve=False, band=1):
    if reserve == 2:
        d = read(
            IRSA + "ibe/search/wise/merge/merge_p1bm_frm",
            ROOT / "merge.csv",
            {"POS": "126.360534,-22.536761", "INTERSECT": "CENTER", "ct": "csv"},
        )
        return d[(d.mjd_obs < 56000) & (d.band == band) & (d.qual_frame > 0)].sort_values("mjd_obs")
    d = inventory(key)
    return d[(d.train != reserve) & (d.band == band) & (d.qual_frame > 0)]


def fetch(key, reserve=False, band=1):
    field(key)
    d = frames(key, reserve, band)
    with ThreadPoolExecutor(4) as pool:
        for i, dst in enumerate(pool.map(lambda row: get(key, row), d.itertuples())):
            if (i + 1) % 25 == 0 or i + 1 == len(d):
                print(key, i + 1, len(d), dst.name, dst.stat().st_size, flush=True)


def cc():
    from astropy.table import Table
    from astropy.timeseries import LombScargle

    dest = ROOT / "CC.tbl"
    if not dest.exists():
        r = requests.get(
            IRSA + "cgi-bin/Gator/nph-query",
            params={
                "catalog": "neowiser_p1bs_psd",
                "spatial": "Cone",
                "objstr": "183.02445 +22.53298",
                "radius": 3,
                "radunits": "arcsec",
                "outfmt": 1,
                "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,qual_frame,cc_flags",
            },
            timeout=160,
        )
        r.raise_for_status()
        assert b"w1mpro" in r.content[:20000]
        dest.write_bytes(r.content)
    d = Table.read(dest, format="ascii.ipac").to_pandas().sort_values("mjd")
    a = d[(d.qual_frame > 0) & d.w1sigmpro.gt(0)]
    print(len(d), len(a))
    t = bary(a.mjd, "CC")
    f, p = LombScargle(t, a.w1mpro, a.w1sigmpro).autopower(
        minimum_frequency=2, maximum_frequency=48, samples_per_peak=8
    )
    ix = p.argmax()
    print(f[ix], 1 / f[ix], p[ix])


if __name__ == "__main__":
    if "--2010" in sys.argv:
        for band in [1, 2]:
            fetch("ayj", 2, band)
    elif "--bench" in sys.argv:
        cc()
        fetch("CC")
    else:
        fetch("ayj", "--reserve" in sys.argv, 2 if "--w2" in sys.argv else 1)
