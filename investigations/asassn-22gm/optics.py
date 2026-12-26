"""Interpolate TESS flight response functions and localize field stars."""

import re
import time
import warnings
from urllib.parse import urljoin

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS
from bs4 import BeautifulSoup
from cutouts import SECTORS, cut
from scipy.ndimage import map_coordinates
from timing import CACHE, DEC, RA


def cached(url, path):
    if not path.is_file():
        for j in range(4):
            try:
                r = requests.get(url, timeout=(20, 90))
                r.raise_for_status()
                if path.suffix == ".fits":
                    assert r.content.startswith(b"SIMPLE")
                path.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError):
                if j == 3:
                    raise
                time.sleep(4 + 5 * j)
    return path


PRFS = "https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/"


def flight(cam, ccd, px, py):
    base = PRFS + f"cam{cam}_ccd{ccd}/"
    p = cached(base, CACHE / f"prfs{cam}_{ccd}.html")
    files = {}
    for a in BeautifulSoup(p.read_bytes(), "html.parser").select("a[href]"):
        url = a["href"]
        r = re.fullmatch(r"tess\d+-prf-\d-\d-row(\d+)-col(\d+)[.]fits", url)
        if r:
            files[(int(r[2]), int(r[1]))] = url

    def bracket(k, where):
        z = np.unique([t[k] for t in files])
        i = np.searchsorted(z, where)
        i = min(max(i, 1), len(z) - 1)
        frac = (where - z[i - 1]) / (z[i] - z[i - 1])
        return [(z[i - 1], 1 - frac), (z[i], frac)]

    prf = np.zeros((117, 117))
    for x, u in bracket(0, px):
        for y, v in bracket(1, py):
            key = files[(x, y)]
            val = fits.getdata(cached(urljoin(base, key), CACHE / key))
            prf += u * v * val
    return prf


def optics(s):
    with fits.open(cut(s)) as h:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            w = WCS(h[2].header)
        x, y = map(float, w.world_to_pixel_values(RA, DEC))
        cam, ccd = h[0].header["CAMERA"], h[0].header["CCD"]
        a = h[1].header
        u, v = a["1CRV5P"], a["2CRV5P"]
        grid = flight(cam, ccd, u + x, v + y)
    return x, y, w, grid


def response(grid, x, y):
    iy, ix = np.indices((15, 15))
    return map_coordinates(grid, [58 + 9 * (iy - y), 58 + 9 * (ix - x)], order=1, mode="constant")


if __name__ == "__main__":
    for s in SECTORS:
        x, y, w, g = optics(s)
        print(s, x, y, response(g, x, y).sum(), flush=True)
