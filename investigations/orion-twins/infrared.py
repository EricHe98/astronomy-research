"""Auxiliary epoch check in forced NEOWISE imaging, including non-detections."""

from obtain import fetch, days, C, objects
from geometry import EPOCH, P, GAP, cyc
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
import numpy as np
import pandas as pd
import requests, io, time, warnings

URL = "https://irsa.ipac.caltech.edu/ibe/"
POS = "83.84104,-5.76905"


def frames():
    p = fetch(
        "ibe.csv",
        URL + "search/wise/neowiser/p1bm_frm",
        dict(POS=POS, INTERSECT="CENTER", ct="csv"),
        b"scan_id",
    )
    return pd.read_csv(p)


def inventory():
    d = frames().sort_values(["mjd_obs", "band"]).reset_index(drop=True)
    d["t"] = days(
        d.mjd_obs + 2400000.5 - (0.57 + (d.mjd_obs < 57196.47882488)) / 86400, "jd"
    )
    h = 24 * cyc(d.t - EPOCH, P)
    d["j"] = (abs(h - GAP * 24) < abs(h)).astype(int)
    d["h"] = h - d.j * 24 * GAP
    d["night"] = (d.t.diff() > 3).cumsum()
    return d


def aws(r):
    n = f"{int(r.frame_num):03d}"
    stem = f"{r.scan_id}{n}-w{r.band}-int-1b.fits"
    u = f"https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/images/p1bm_frm/{r.scangrp}/{r.scan_id}/{n}/{stem}"
    return u, stem


def stripe(r):
    url, key = aws(r)
    p = C / (key + ".strip.npz")
    if not p.exists():

        def part(a, b):
            for i in range(4):
                try:
                    req = requests.get(
                        url, headers={"Range": f"bytes={a}-{b-1}"}, timeout=(15, 55)
                    )
                    req.raise_for_status()
                    if req.status_code != 206 or len(req.content) != b - a:
                        raise ValueError("bad length")
                    return req.content
                except (ValueError, requests.RequestException):
                    if i == 3:
                        raise
                    time.sleep(2**i)

        head = part(0, 57600)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with fits.open(io.BytesIO(head)) as hd:
                h = hd[0].header
                start = hd[0].fileinfo()["datLoc"]
                ny, nx = hd[0].shape
                assert h["BITPIX"] == -32 and abs(h["MJD_OBS"] - r.mjd_obs) < 0.0002
                x, y = WCS(h).all_world2pix([objects["bd"]], 0)[0]
                assert -4 < x < nx + 4 and -4 < y < ny + 4
                a = max(0, int(y) - 55)
                b = min(ny, int(y) + 56)
                data = part(start + a * nx * 4, start + b * nx * 4)
                f = np.frombuffer(data, ">f4").reshape(b - a, nx)
                lo = max(0, int(x) - 56)
                hi = min(nx, int(x) + 57)
                np.savez_compressed(
                    p,
                    f=f[:, lo:hi],
                    xy=[x - lo, y - a],
                    zp=h["MAGZP"],
                    origin=[lo, a],
                    head=np.frombuffer(head[:start], np.uint8),
                )
    return np.load(p)


def wanted():
    d = inventory()
    return d[(d.groupby("night").h.transform(lambda x: abs(x).min()) < 7.25)]


def field():
    p = fetch(
        "irfield.tbl",
        "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query",
        dict(
            catalog="allwise_p3as_psd",
            spatial="Cone",
            objstr="83.84104 -5.76905",
            radius=132,
            radunits="arcsec",
            outfmt=1,
        ),
        b"w1mpro",
    )
    d = Table.read(p, format="ascii.ipac").to_pandas().sort_values("dist")
    assert d.iloc[0].dist < 0.5
    sky = d[["ra", "dec"]].to_numpy(copy=True)
    sky[0] = objects["bd"]
    sep = np.linalg.norm((sky[:, None] - sky[None]) * [3582, 3600], axis=-1)
    d["nearby"] = np.sum(sep < 14, axis=1) - 1
    return d, sky


def one(f, xc, yc, mode):
    a, b = np.rint([xc, yc]).astype(int)
    if a < 5 or b < 5 or a + 5 >= f.shape[1] or b + 5 >= f.shape[0]:
        return np.nan
    val = f[b - 5 : b + 6, a - 5 : a + 6].astype(float)
    yy, xx = np.mgrid[-5:6, -5:6]
    x = xx + a - xc
    y = yy + b - yc
    good = np.isfinite(val)
    r = np.hypot(x, y)
    if good[r < 1.65].mean() < 0.75:
        return np.nan
    if mode == 0:
        # Pair each column with its own two sky strips to absorb streaks.
        ok = (r >= 3.2) & good
        for j in range(11):
            if ok[:, j].sum() < 3:
                good[:, j] = False
            else:
                val[:, j] -= np.median(val[:, j][ok[:, j]])
    ok = good & (r < 3.8)
    if ok.sum() < 28:
        return np.nan
    p = np.exp(-0.5 * (r[ok] / 0.94) ** 2)
    A = np.column_stack([p, x[ok], y[ok], np.ones(len(p))])
    return np.linalg.lstsq(A, val[ok], rcond=None)[0][0]


def reduce_frames():
    d = wanted().copy()
    tab, sky = field()

    def single(r):
        z = stripe(r)
        f = z["f"]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            w = WCS(fits.Header.fromstring(z["head"].tobytes()))
            pts = w.all_world2pix(sky, 0) - z["origin"]
        mags = tab[f"w{r.band}mpro"]
        return np.array([[one(f, x, y, m) for x, y in pts] for m in [0, 1]]) / 10 ** (
            0.4 * (float(z["zp"]) - mags.to_numpy())
        )

    flux = np.array([single(r) for r in d.itertuples()])
    ref = (tab.nearby == 0) & (tab.w1mpro < 12.6) & (tab.w1mpro > 9)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for b in [1, 2]:
            k = d.band.to_numpy() == b
            raw = flux[k] / np.nanmedian(flux[k], axis=0)
            flux[k] = raw / np.nanmedian(raw[:, :, ref], axis=2)[:, :, None]
    return d, tab, flux
