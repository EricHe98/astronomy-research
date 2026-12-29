"""Cutouts and signed photometry from the public IRSA science images."""

import argparse
import hashlib
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import local

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS

C = Path("../../data/cache")
Z = C / "ztf"

client = local()
BASE = "https://irsa.ipac.caltech.edu/ibe/"


def select(x):
    x = x.copy()
    x["year"] = x.filefracday // 10**10
    x = x[
        (x.year <= 2026)
        & (x.filefracday <= 20261028488356)
        & (x.fid <= 2)
        & (x.exptime == 30)
        & (x.maglimit >= 20.15)
        & (x.seeing <= 3)
        & ((x.infobits & 0xFFFFFF) == 0)
    ]
    x = x.sort_values(["maglimit", "filefracday"], ascending=[False, True])
    return pd.concat(
        [x[x.year <= 2021].groupby(["year", "fid"]).head(50), x[x.year > 2021]]
    ).sort_values("filefracday")


def roster():
    f = C / "zfull"
    if not f.exists():
        params = {
            "POS": "121.595633,15.458612",
            "INTERSECT": "CENTER",
            "ct": "csv",
            "COLUMNS": "filefracday,expid,field,ccdid,qid,fid,obsjd,seeing,maglimit,exptime,infobits",
        }
        r = requests.get(BASE + "search/ztf/products/sci", params=params, timeout=90)
        r.raise_for_status()
        assert r.content.startswith(b"in_row_id")
        f.write_bytes(r.content)
    data = select(pd.read_csv(f))
    assert data.expid.nunique() == len(data) == 891
    return data


def fetch(r):
    d = str(r.filefracday)
    band = "gr"[r.fid - 1]
    key = f"{d[:4]}/{d[4:8]}/{d[8:]}/ztf_{d}_{r.field:06d}_z{band}_c{r.ccdid:02d}_o_q{r.qid}_sciimg.fits"
    f = Z / f"{r.expid}.fits"
    if f.is_file():
        return True
    if not hasattr(client, "session"):
        client.session = requests.Session()
    for attempt in range(4):
        try:
            resp = client.session.get(
                BASE + "data/ztf/products/sci/" + key,
                params={
                    "center": "121.595633,15.458612",
                    "size": "52arcsec",
                    "gzip": "false",
                },
                timeout=(12, 45),
            )
            resp.raise_for_status()
            assert resp.content[:6] == b"SIMPLE" and len(resp.content) % 2880 == 0
            f.write_bytes(resp.content)
            return True
        except (requests.RequestException, AssertionError) as e:
            if attempt == 3:
                print("Unavailable", r.expid, str(e)[:95], flush=True)
                break
            pause = getattr(getattr(e, "response", None), "headers", {}).get(
                "Retry-After", "0"
            )
            time.sleep(max(float(pause) if pause.isdigit() else 0, 3 * 2**attempt))
    return False


def get_images(late):
    Z.mkdir(parents=True, exist_ok=True)
    x = roster()
    x = x[(x.year > 2021) == late]
    with ThreadPoolExecutor(3) as pool:
        for i, v in enumerate(pool.map(fetch, x.itertuples())):
            if (i + 1) % 80 == 0:
                print(i + 1, len(x), flush=True)
    print("missing", sum(not (Z / f"{i}.fits").exists() for i in x.expid), flush=True)


# Gaia DR3 positions of HM Cnc and the redder field source 10.93 arcsec south.
POS = SkyCoord([121.5956334, 121.5957228], [15.45861172, 15.45557638], unit="deg")
LOC = EarthLocation.from_geodetic(-116.8598, 33.3563, 1706)


def read(r):
    f = Z / f"{r.expid}.fits"
    if not f.exists():
        return {"status": "missing"}
    im, a = fits.getdata(f, header=True)
    assert a["EXPID"] == r.expid and abs(a["OBSJD"] - r.obsjd) < 1e-6
    assert a["EXPTIME"] == 30 and a["FILTER"] == "ZTF_" + "gr"[r.fid - 1]
    w = WCS(a).celestial
    x, y = w.world_to_pixel(POS)
    yy, xx = np.indices(im.shape)
    u = xx - x[0]
    v = yy - y[0]
    keep = (np.hypot(u, v) < 20) & np.isfinite(im)
    if keep.sum() < 1100 or not np.all(np.isfinite(im[np.hypot(u, v) < 4])):
        return {"status": "edge"}
    s = a["SEEING"] / 2.355

    def template(x0, y0):
        q = np.exp(-0.5 * ((xx - x0) ** 2 + (yy - y0) ** 2) / s**2)
        return q / q.sum()

    t = template(x[0], y[0])
    n = template(x[1], y[1])
    A = np.stack([t, n, np.ones_like(t), u, v], axis=-1)
    # Mask other field objects only outside the two cores.
    z = im[keep]
    sky = np.median(z)
    noise = 1.4826 * np.median(abs(z - sky))
    if not noise > 0:
        return {"status": "noise"}
    m = keep & (
        (np.abs(im - sky) < 4 * noise)
        | (np.hypot(u, v) < 4)
        | (np.hypot(xx - x[1], yy - y[1]) < 4)
    )
    cov = np.linalg.inv(A[m].T @ A[m])
    coeff = cov @ A[m].T @ im[m]
    resid = im - A @ coeff
    blank = template(x[0] + 11, y[0])
    aper = np.hypot(u, v) < 2.5
    scale = 10 ** (0.4 * (23.9 - a["MAGZP"]))
    return {
        "status": "ok",
        "pixels": hashlib.sha256(im.astype("<f4").tobytes()).hexdigest(),
        "jd": a["OBSJD"],
        "flux": coeff[0] * scale,
        "err": np.sqrt(cov[0, 0]) * noise * scale,
        "star": coeff[1] * scale,
        "blank": np.nansum(resid * blank) / np.sum(blank**2) * scale,
        "ap": (coeff[0] + resid[aper].sum() / t[aper].sum()) * scale,
    }


def export(check=False):
    iers.conf.auto_download = False
    x = roster()
    p = pd.DataFrame([read(r) for r in x.itertuples()], index=x.index)
    cols = ["filefracday", "expid", "field", "ccdid", "qid", "fid", "year"]
    x = pd.concat([x[cols], p], axis=1)
    ok = x.status == "ok"
    t = Time(x.jd[ok].to_numpy() + 15 / 86400, format="jd", scale="utc", location=LOC)
    x.loc[ok, "bmjd"] = (t.tdb + t.light_travel_time(POS[0])).mjd
    print(pd.crosstab(x.year, x.status))
    if check:
        ref = pd.read_csv("ztf.csv")
        pd.testing.assert_frame_equal(
            ref, x.reset_index(drop=True), check_dtype=False, rtol=1e-8, atol=3e-7
        )
        print("ZTF pixels and measurements agree.")
    else:
        x.to_csv("ztf.csv", float_format="%.13g", index=False, lineterminator="\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--late", action="store_true")
    ap.add_argument("--export", action="store_true")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.export or args.check:
        export(args.check)
    else:
        get_images(args.late)
