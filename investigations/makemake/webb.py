"""Independent Webb check. Public pipeline cubes only."""

import numpy as np
from astropy.io import fits
from orbit import geometry


def get_cube(visit):
    from obtain import CACHE
    from geometry import webb, wkey
    import requests, time

    name = visit.split("-")[-1].lower()
    path = next(r["obs_id"] + "_s3d.fits" for r in webb() if wkey(r) == visit)
    f = CACHE / path
    if f.exists():
        return f
    for n in range(4):
        try:
            tmp = f.with_suffix(".part")
            with requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file",
                params={"uri": "mast:JWST/product/" + path},
                stream=True,
                timeout=100,
            ) as res:
                res.raise_for_status()
                with tmp.open("wb") as out:
                    for chunk in res.iter_content(2**20):
                        out.write(chunk)
            with fits.open(tmp) as h:
                assert (
                    h[0].header["GRATING"].lower() == name
                    and h["SCI"].data.ndim == 3
                    and h["DQ"].data.shape == h["SCI"].data.shape
                )
            tmp.replace(f)
            return f
        except Exception as e:
            if n == 3:
                raise
            time.sleep(2 + n)


def collapse(f, key):
    import warnings, hashlib
    from scipy.ndimage import gaussian_filter

    with fits.open(f) as h, warnings.catch_warnings():
        warnings.filterwarnings("ignore", "All-NaN")
        a = h["SCI"].header
        I = h["SCI"].data.copy()
        I[(h["DQ"].data & 1) != 0] = np.nan
        wave = (np.arange(len(I)) + 1 - a["CRPIX3"]) * a["CDELT3"] + a["CRVAL3"]
        assert (
            a["PC1_1"] == -1
            and a["PC2_2"] == 1
            and a["PC1_2"] == 0
            and abs(a["CDELT1"] * 3600 - 0.1) < 0.00001
        )
        im = np.nanmedian(I, axis=0)
        y, x = np.unravel_index(
            np.nanargmax(gaussian_filter(np.nan_to_num(im), 1)), im.shape
        )
        J = I[:, y - 9 : y + 10, x - 9 : x + 10]
        assert J.shape[1:] == (19, 19)
        lo, mid, hi, ref1, ref2 = {
            "G140M": (1.645, 1.68, 1.735, 1.49, 1.54),
            "G235M": (2.19, 2.26, 2.37, 2.05, 2.15),
        }.get(key[-5:], (3.18, 3.38, 3.58, 3.65, 4.05))
        bands = [(lo, mid), (mid, hi), (lo, hi), (ref1, ref2)]
        maps = []
        for l, r in bands:
            m = J[(wave >= l) & (wave < r) & np.isfinite(I[:, y, x])]
            assert len(m) >= 20
            maps.append(np.nanmedian(m, axis=0))
        return {
            key: np.array(maps),
            key + "_hash": np.array(hashlib.sha256(f.read_bytes()).hexdigest()),
        }


def build():
    from concurrent.futures import ThreadPoolExecutor

    data = {}
    keys = [k for k in geometry() if k.startswith("jw")]
    with ThreadPoolExecutor(3) as pool:
        for key, f in zip(keys, pool.map(get_cube, keys)):
            data.update(collapse(f, key))
    np.savez_compressed("webb.npz", **data)


Y, X = np.mgrid[-9:10, -9:10]


def center(im):
    from scipy.optimize import least_squares

    keep = (np.hypot(X, Y) < 3.6) & np.isfinite(im)

    def fun(p):
        u, v, A, b, w = p
        return (
            A * np.exp(-0.5 * ((X[keep] - u) ** 2 + (Y[keep] - v) ** 2) / w**2)
            + b
            - im[keep]
        )

    p = least_squares(
        fun,
        [0, 0, im[9, 9], 0, 0.85],
        bounds=([-1.3, -1.3, 0, -np.inf, 0.4], [1.3, 1.3, np.inf, np.inf, 1.5]),
    )
    assert p.success
    return p.x


def maps(block, channel=2):
    # Compare the peak-normalized absorption band with a neighboring continuum.
    b = block[channel]
    c = block[3]
    x, y, a, _, _ = center(b)
    U, V = (x - X) * 100, (Y - y) * 100
    return U, V, b / a - c / center(c)[2]


def response(data, offset, channel=2):
    from scipy.ndimage import map_coordinates

    U, V, d = maps(data, channel)
    e, n = offset
    r = np.hypot(e, n)
    phi = np.arctan2(e, n) + np.arange(180) * np.pi / 90

    # Odd part of image cancels even-symmetric PSF.
    def measure(e, n):
        return map_coordinates(
            d,
            [9 + (n - V[9, 9]) / 100, 9 + (U[9, 9] - e) / 100],
            order=1,
            mode="constant",
            cval=np.nan,
        )

    w = measure(r * np.sin(phi), r * np.cos(phi))
    return w - np.roll(w, 90)


if __name__ == "__main__":
    build()
