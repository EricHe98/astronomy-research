"""Calibrated Hubble cutouts. GO 9072 is fetched only for the reserve test."""

from obtain import C
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
import numpy as np
import requests, time

SETS = {
    "1999": ["u5es0801r", "u5es0802r"],
    "2001": [
        "u6gb01" + k for k in ("01m", "02m", "03m", "04m", "05m", "06r", "07m", "08m")
    ],
    "Jan03": [
        "u8if01" + k for k in ("01m", "02m", "03m", "04m", "05r", "06m", "07m", "08m")
    ],
    "Dec03": [
        "u8tp01" + k for k in ("01m", "02m", "03m", "04m", "05m", "06m", "07m", "08m")
    ],
    "2012": ["ibt803010", "ibt803020"],
}


def get(k):
    f = k + ("_drc.fits" if k.startswith("i") else "_c0m.fits")
    path = C / f
    C.mkdir(exist_ok=True, parents=True)
    if not path.exists():
        for i in range(3):
            try:
                r = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": "mast:HST/product/" + f},
                    timeout=80,
                )
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0
                path.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError):
                if i == 2:
                    raise
                time.sleep(3)
    return path


def check(k):
    with fits.open(get(k)) as x:
        p, h = x[0].header, x[1].header
        print(
            k,
            len(x),
            x[1].data.shape,
            p["EXPTIME"],
            p["EXPSTART"],
            h.get("ORIENTAT"),
            h.get("CRPIX1"),
            h.get("CD1_1"),
            np.nanmax(x[1].data),
            flush=True,
        )


def fetch(keys):
    with ThreadPoolExecutor(3) as e:
        list(e.map(check, [k for key in keys for k in SETS[key]]))


if __name__ == "__main__":
    import sys

    fetch(sys.argv[1:])
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter
from functools import lru_cache


@lru_cache(None)
def crop(k):
    from astropy.wcs import WCS
    import warnings

    with fits.open(get(k)) as x:
        h = x[1].header
        z = x[1].data
        uv = k.startswith("i")
        f = gaussian_filter(np.clip(z, 0, 500), 1.2)
        j, i = (
            np.array(
                np.unravel_index(f[80:-80, 80:-80].argmax(), f[80:-80, 80:-80].shape)
            )
            + 80
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            w = WCS(h, x)
        j0, i0 = j - 19, i - 19
        ri = rj = 19.0
        sky = w.all_pix2world([[i, j], [i + 1, j], [i, j + 1]], 0)
        L = (
            (sky[1:] - sky[0]).T * np.array([[np.cos(np.deg2rad(sky[0, 1]))], [1.0]])
        ) * 3.6e6
        return (
            np.array(z[j0 : j + 20, i0 : i + 20], float),
            L,
            x[0].header["EXPTIME"],
            x[0].header["EXPSTART"],
        )


def moff(x, y, x0, y0, amp, size, beta):
    return amp * (1 + ((x - x0) ** 2 + (y - y0) ** 2) / size**2) ** (-beta)


def core(z, c0, rad, sat, slope=True, w=1.5):
    y, x = np.indices(z.shape)
    cx, cy = c0
    ok = ((x - cx) ** 2 + (y - cy) ** 2 <= rad**2) & (z < sat) & np.isfinite(z)
    x, y, q = x[ok], y[ok], z[ok]
    sky = np.percentile(q, 20)
    amp = max(q.max() - sky, 1.0)

    def res(a):
        model = moff(x, y, *a[:5]) + a[5]
        if slope:
            model += a[6] * (x - cx) + a[7] * (y - cy)
        return (q - model) / np.sqrt(4 + np.abs(q))

    lo = [cx - 2.0, cy - 2.0, 0, 0.55, 1.01, -np.inf, -np.inf, -np.inf]
    hi = [cx + 2.0, cy + 2.0, 1e7, 4.5, 5, np.inf, np.inf, np.inf]
    a = least_squares(
        res,
        [cx, cy, amp, w, 2, sky, 0.0, 0.0],
        bounds=(lo, hi),
        loss="soft_l1",
        x_scale="jac",
        max_nfev=500,
    )
    return a.x, a.success


def contrast(z, L, sky, rad=3.3):
    a, ok = core(z, [19, 19], 5.0, 2900, False)
    b = a[:2] + np.linalg.solve(L, sky)
    # Empirical subtraction of opposite-side primary light by rotation.
    from scipy.ndimage import map_coordinates

    y, x = np.indices(z.shape, dtype=float)
    diff = z - map_coordinates(z, [2 * a[1] - y, 2 * a[0] - x], order=1, mode="nearest")
    q, good = core(diff, b, rad, np.inf)
    return L @ (q[:2] - a[:2]), ok and good, a, q


def products(keys, name):
    rows = {}
    for key in keys:
        for k in SETS[key]:
            z, L, dt, t = crop(k)
            rows[k] = z.astype("f4")
            rows["meta" + k] = np.r_[t, dt, L.ravel()]
    np.savez_compressed(name, **rows)


def center(z):
    from scipy.ndimage import map_coordinates

    a, good = core(z, [19, 19], 5.0, 2900, False)
    if not good:
        raise RuntimeError("primary centroid did not converge")
    y, x = np.indices(z.shape, dtype=float)
    rot = map_coordinates(z, [2 * a[1] - y, 2 * a[0] - x], order=1, mode="nearest")
    return a[:2], z - rot


def peaks(z, L, uv=False, rad=3.3):
    a, diff = center(z)
    y, x = np.indices(z.shape, dtype=float)
    r = np.hypot(x - a[0], y - a[1])
    ok = ((r >= 4.5) & (r < 7)) if uv else ((r >= 6.5) & (r < 12.5))
    q = gaussian_filter(
        np.where(r > (3.6 if uv else 5.5), np.clip(diff, -2000, 2000), 0), 0.84
    )
    j, i = np.unravel_index(np.argmax(np.where(ok, q, -np.inf)), q.shape)
    b, good = core(diff, [i, j], rad, np.inf)
    return L @ (b[:2] - a), good, q[j, i], b[2]


def measure(f, keys):
    import pandas as pd

    rows = []
    for key in keys:
        for k in SETS[key]:
            t, ex, *v = f["meta" + k]
            L = np.array(v).reshape(2, 2)
            z = f[k].astype(float)
            sky, ok, peak, amp = peaks(z, L, key == "2012")
            rows.append([key, k, t, ex, *sky, ok, peak, amp])
    return pd.DataFrame(
        rows, columns="date root mjd exp east north ok peak amplitude".split()
    )


def recovery(f, keys):
    # Artificial companions use each dither's own short primary image,
    # testing the Moffat estimator against real PSF wings and structured sky.
    from scipy.ndimage import shift

    out = []
    for key in keys:
        ids = SETS[key]
        for j in range(0, len(ids), 2):
            k, l = ids[j : j + 2]
            t, ex, *v = f["meta" + l]
            z = f[l].astype(float)
            L = np.array(v).reshape(2, 2)
            a, _ = center(z)
            psf = f[k].astype(float)
            b, _ = center(psf)
            y, x = np.indices(psf.shape)
            norm = np.hypot(x - b[0], y - b[1])
            psf = psf - np.median(psf[(norm > 4) & (norm < 6)])
            psf[norm >= 4.5] = 0
            psf *= 1000 / np.max(psf)
            for ang in np.arange(0, 360, 30):
                sky = 410 * np.array([np.sin(np.deg2rad(ang)), np.cos(np.deg2rad(ang))])
                u = a + np.linalg.solve(L, sky)
                patch = z + shift(psf, (u - b)[::-1], order=3)
                p, ok, *_ = contrast(patch, L, sky)
                out.append([t, ang, *list(p - sky), ok])
    return np.array(out)
