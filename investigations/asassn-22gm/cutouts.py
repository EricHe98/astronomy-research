"""Retrieve TESS full-frame cutouts and record their cadence and position."""

import hashlib
import io
import sys
import time
import warnings
import zipfile

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS
from timing import CACHE, DAY, DEC, RA

SECTORS = [67, 94, 104, 105, 13, 27]
API = "https://mast.stsci.edu/tesscut/api/v0.1/"


def cut(s):
    path = CACHE / f"ffi{s}.fits"
    if not path.exists():
        params = dict(ra=RA, dec=DEC, sector=s, x=15, y=15, units="px")
        resp = requests.get(API + "astrocut", params=params, timeout=(30, 420))
        resp.raise_for_status()
        if not resp.content.startswith(b"PK"):
            raise ValueError(resp.content[:160])
        with zipfile.ZipFile(io.BytesIO(resp.content)) as z:
            (name,) = [v for v in z.namelist() if v.endswith(".fits")]
            data = z.read(name)
            assert data.startswith(b"SIMPLE")
            tmp = path.with_suffix(".partial")
            tmp.write_bytes(data)
            tmp.replace(path)
    return path


def inspect(s):
    p = cut(s)
    with fits.open(p) as h:
        hd = h[0].header
        assert int(hd["SECTOR"]) == s
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            x, y = WCS(h[2].header).world_to_pixel_values(RA, DEC)
        t = h[1].data["TIME"]
        t = t[np.isfinite(t)]
        print(
            s,
            len(t),
            hd["CAMERA"],
            hd["CCD"],
            float(x),
            float(y),
            round(np.median(np.diff(t)) * DAY, 4),
            hashlib.sha256(p.read_bytes()).hexdigest(),
            flush=True,
        )


if __name__ == "__main__":
    for sector in map(int, sys.argv[1:]) if sys.argv[1:] else SECTORS:
        try:
            inspect(sector)
        except Exception as exc:
            print("incomplete", sector, type(exc).__name__, str(exc)[:350], flush=True)
        time.sleep(2)
