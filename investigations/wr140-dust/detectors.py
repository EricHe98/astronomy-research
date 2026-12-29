"""Probe the shell matches without using either Webb mosaic for photometry."""

import hashlib
import io
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.ndimage import map_coordinates

from obtain import EPOCHS, C
from patterns import ANGLE, BANDS, MAIN, masks, path

# First 4,450 FITS blocks of the recorded products include SCI, ERR and DQ.
N = 4450 * 2880


def prefix(name):
    import requests

    cache = C / (name + ".raw")
    if cache.exists() and cache.stat().st_size == N:
        return cache.read_bytes()
    for attempt in range(4):
        try:
            with requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file",
                params={"uri": "mast:JWST/product/" + name},
                headers={"Range": f"bytes=0-{N - 1}"},
                timeout=(20, 100),
                stream=True,
            ) as r:
                r.raise_for_status()
                if (
                    r.status_code != 206
                    or not r.headers["Content-Range"].startswith(f"bytes 0-{N - 1}/")
                    or len(r.content) != N
                ):
                    raise OSError("missing FITS range for " + name)
                cache.write_bytes(r.content)
                return r.content
        except (OSError, requests.RequestException):
            if attempt == 3:
                raise
            time.sleep(2 + attempt * 3)


def decode(name):
    from astropy.io import fits
    from astropy.wcs import WCS

    raw = prefix(name)
    f = io.BytesIO(raw)
    ph = fits.Header.fromfile(f)
    assert (
        ph["FILENAME"] == name
        and ph["FILTER"] == "F770W"
        and ph["S_OUTLIR"] == "COMPLETE"
    )
    for key, kind in [("SCI", ">f4"), ("ERR", ">f4"), ("DQ", ">u4")]:
        h = fits.Header.fromfile(f)
        assert h["EXTNAME"] == key and abs(h["BITPIX"]) == 32
        n = h["NAXIS1"] * h["NAXIS2"]
        a = np.frombuffer(raw, dtype=kind, count=n, offset=f.tell()).reshape(
            h["NAXIS2"], h["NAXIS1"]
        )
        if key == "SCI":
            assert h["BUNIT"] == "MJy/sr"
            image = a
            w = WCS(h, fix=False)
        f.seek(f.tell() + 2880 * ((n * 4 + 2879) // 2880))
    assert h["BZERO"] == 2**31 and h["BSCALE"] == 1
    return (
        image,
        w,
        (a == np.uint32(2**31)) & np.isfinite(image),
        hashlib.sha256(raw).hexdigest(),
    )


def scene(w, loc, origin, trace):
    """Two fixed sky models on the real detector grid, before quality masking."""
    from scipy.ndimage import gaussian_filter

    x0, y0 = np.floor(loc.reshape(-1, 2).min(0)).astype(int) - 11
    x1, y1 = np.ceil(loc.reshape(-1, 2).max(0)).astype(int) + 12
    y, x = np.mgrid[y0:y1, x0:x1]
    ra, dec = w.all_pix2world(x, y, 0)
    east = 3600 * (ra - origin[0]) * np.cos(np.deg2rad(origin[1]))
    north = 3600 * (dec - origin[1])
    r = np.hypot(east, north)
    angle = np.degrees(np.arctan2(east, north)) % 360
    env = np.exp(-0.5 * ((angle - 220) / 6.5) ** 2)
    rng = np.random.default_rng(275)
    centers = rng.uniform(207, 233, size=(8, 7))
    flux = np.zeros((2, *x.shape))
    for i, curve in enumerate(trace):
        ridge = env * np.exp(-0.5 * ((r - np.interp(angle, ANGLE, curve)) / 0.26) ** 2)
        for k, line in enumerate([centers[0], centers[i + 1]]):
            knots = sum(
                np.exp(-0.5 * ((angle - center) / 0.55) ** 2) for center in line
            )
            flux[k] += ridge * (1 + 0.25 * knots)
    # Approximate 7.7 micron beam, ignoring PSF wings. Coordinates in x,y pixels.
    models = gaussian_filter(flux, (0, 1.04, 1.04))
    coords = np.moveaxis(loc - [x0, y0], -1, 0)[::-1]
    return np.stack([map_coordinates(im, coords, order=1) for im in models])


def extract(name, world, origin, trace):
    image, w, good, digest = decode(name)
    loc = w.all_world2pix(world.reshape(-1, 2), 0).reshape(world.shape)
    coords = np.moveaxis(loc, -1, 0)[::-1]
    good_here = map_coordinates(good.astype(float), coords, order=1) > 1 - 1e-9
    values = map_coordinates(np.where(good, image, 0.0), coords, order=1)
    models = scene(w, loc, origin, trace)
    return np.where(good_here, values, np.nan), digest, np.where(good_here, models, 0)


def build(j):
    from astropy.io import fits
    from astropy.wcs import WCS

    from obtain import coordinates

    z = dict(np.load(f"{2022 + j}.npz"))
    b = BANDS[0]
    meta = z[b + "_meta"]
    trace = path(z, j * 0.371)[MAIN]
    valid = masks(trace, meta, z[b + "_field"], 0)
    # Native detector coordinates for every point within each shell and both flanks.
    dr = np.arange(-32, 33) * 0.05
    r = trace[None, :, :] + dr[:, None, None]
    theta = np.deg2rad(ANGLE)
    with fits.open(C / f"{EPOCHS[j]}_miri_{b}_i2d.fits") as h:
        w = WCS(h["SCI"].header, fix=False)
        _, inv = coordinates(w, h[0].header)
        pix = (
            meta[8:10]
            + np.stack([r * np.sin(theta), r * np.cos(theta)], axis=-1) @ inv.T
        )
        world = w.all_pix2world(pix.reshape(-1, 2), 0).reshape(pix.shape)
        origin = w.all_pix2world(meta[None, 8:10], 0)[0]
        names = list(h["HDRTAB"].data["FILENAME"])
    assert len(set(names)) == len(names) == 12
    with ThreadPoolExecutor(2) as pool:
        z = list(pool.map(lambda name: extract(name, world, origin, trace), names))
    # Require original DQ=0 camera samples, including all positive-weight neighbors.
    # Save each exposure numerator and support at each of the three radial positions.
    raw = np.stack([item[0] for item in z])
    wt = np.exp(
        -0.5 * ((dr[None, :] - np.array([0.0, -0.94, 0.94])[:, None]) / 0.16) ** 2
    )
    wt /= wt.sum(axis=1, keepdims=True)
    totals = np.einsum("ij,njkl->nikl", wt, np.nan_to_num(raw))
    support = np.einsum("ij,njkl->nikl", wt, np.isfinite(raw))
    test = np.einsum("ij,bjkl->bikl", wt, sum(item[2] for item in z))
    return {
        "planted": test.astype("f4"),
        "sums": totals.astype("f4"),
        "support": support.astype("f4"),
        "valid": valid,
        "trace": trace,
        "names": np.array(names, dtype="U60"),
        "sha": np.array([item[1] for item in z]),
    }


def direct(d, j, half=None, minimum=1, model=None):
    from patterns import fine

    take = slice(None) if half is None else slice(half, None, 2)
    sums = d["sums"][j, take].astype(float).sum(axis=0)
    wt = d["support"][j, take].astype(float).sum(axis=0)
    if model is not None:
        assert half is None
        sums = d["planted"][j, model]
    m = wt.min(axis=0) >= minimum
    a, l, r = sums / np.maximum(1e-6, wt)
    sky = a - (l + r) * 0.5
    return fine(sky, m & d["valid"][j], d["trace"][j], 0)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--create", action="store_true")
    a = p.parse_args()
    with open("detector.npz", "xb" if a.create else "rb") as stream:
        visits = [build(j) for j in (0, 1)]
        fields = {k: np.stack([z[k] for z in visits]) for k in visits[0]}
        if a.create:
            np.savez_compressed(stream, **fields)
        else:
            with np.load(stream) as old:
                for key, value in fields.items():
                    if key in ("names", "sha", "valid"):
                        np.testing.assert_array_equal(old[key], value)
                    else:
                        np.testing.assert_allclose(
                            old[key], value, rtol=2e-6, atol=1e-5
                        )
            print("Replayed both visits from 24 calibrated detector images")
