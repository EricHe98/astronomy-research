"""Read strips of public NIRCam i2d and WFC3 drc SCI extensions over HTTP byte ranges."""

import csv
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

C = Path("../../data/cache")
star = SkyCoord(83.8667, -69.26975, unit="deg")


def wcs(f):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(f) as h:
            hdr = h[1].header
            assert hdr["BITPIX"] == -32 and hdr["EXTNAME"] == "SCI"
            return WCS(hdr), h[1].fileinfo()["datLoc"], (hdr["NAXIS2"], hdr["NAXIS1"])


def get(name, i, last):
    C.mkdir(parents=True, exist_ok=True)
    for n in range(4):
        try:
            r = requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file/",
                params={
                    "uri": (
                        "mast:HST/product/"
                        if name.startswith("hst")
                        else "mast:JWST/product/"
                    )
                    + name
                },
                headers={"Range": f"bytes={i}-{last}"},
                timeout=(20, 180),
            )
            r.raise_for_status()
            assert r.status_code == 206 and r.headers["Content-Range"].startswith(
                f"bytes {i}-{last}/"
            ), str(r.headers.get("Content-Range"))
            assert len(r.content) == last - i + 1
            return r.content
        except Exception:
            if n == 3:
                raise
            time.sleep(2 + n)


def read(name):
    f = C / (name + ".head")
    if not f.exists():
        f.write_bytes(get(name, 0, 115199))
    w, off, (ny, nx) = wcs(f)
    x, y = map(float, w.world_to_pixel(star))
    sc = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    r = int(7 / sc)
    a, b = max(0, int(y) - r), min(ny, int(y) + r)
    assert b > a and 0 < x < nx and a < y < b
    file = C / (name + ".dat")
    if not file.exists():
        buf = get(name, off + 4 * nx * a, off + 4 * nx * b - 1)
        file.write_bytes(buf)
    im = np.memmap(file, mode="r", dtype=">f4", shape=(b - a, nx))
    return w, im, np.array([x, y - a]), a


def download(row):
    n = row["name"]
    _w, im, xy, _a = read(n)
    print(n, im.shape, xy.round(2), np.isfinite(im).mean().round(4), flush=True)


def select(mode):
    with open("frames.csv") as f:
        return [
            r
            for r in csv.DictReader(f)
            if r["stage"] == mode or (mode == "all" and r["stage"] != "off")
        ]


if __name__ == "__main__":
    import sys

    if sys.argv[1] == "off":
        for r in select("off"):
            f = C / (r["name"] + ".head")
            if not f.exists():
                f.write_bytes(get(r["name"], 0, 115199))
            w, _, (ny, nx) = wcs(f)
            x, y = w.world_to_pixel(star)
            assert x < 0 or y < 0 or x >= nx or y >= ny
            print(r["name"], x, y, nx, ny)
        sys.exit(0)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(download, select(sys.argv[1])))
