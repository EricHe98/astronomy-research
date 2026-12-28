"""Extract registered sky stamps from public MAST mosaics with byte-range checks."""

import argparse
import hashlib
import io
import time
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

CACHE = Path("../../data/cache")
CENTER = [277.487, 1.2462]
URL = "https://mast.stsci.edu/api/v0.1/Download/file/"
HST = {"h17": "iczc50010", "h18": "idth01030", "color": "idth01020"}
JW = {
    "23": "jw01611-o002_t004_nircam_clear-",
    "24": "jw05552-o005_t005_nircam_clear-",
    "25": "jw07087-o001_t001_nircam_clear-",
}
PHASES = {
    "hst": list(HST),
    "primary": ["23f210m", "25f210m"],
    "red": ["23f360m", "24f360m", "25f360m"],
    "other": ["23f140m", "24f200w", "25f162m"],
}


def uri(k):
    if k in HST:
        return f"mast:HST/product/{HST[k]}_drz.fits"
    pre = JW[k[:2]]
    if k == "25f162m":
        pre = pre.replace("clear", "f150w2")
    return "mast:JWST/product/" + pre + k[2:] + "_i2d.fits"


def get(k, start, n):
    import requests

    f = CACHE / f"{k}-{start}-{n}.fits"
    if not f.exists():
        for i in range(4):
            try:
                r = requests.get(
                    URL,
                    params={"uri": uri(k)},
                    headers={"Range": f"bytes={start}-{start + n - 1}"},
                    timeout=(12, 105),
                )
                r.raise_for_status()
                if (
                    r.status_code != 206
                    or not r.headers.get("Content-Range", "").startswith(
                        f"bytes {start}-{start + n - 1}/"
                    )
                    or len(r.content) != n
                ):
                    raise ValueError(
                        (r.status_code, len(r.content), r.headers.get("Content-Range"))
                    )
                f.write_bytes(r.content)
                break
            except (requests.RequestException, ValueError) as e:
                if i == 3:
                    raise
                print(k, str(e)[:130], flush=True)
                time.sleep(2 ** (i + 1))
    assert f.stat().st_size == n
    return f.read_bytes()


def header(k):
    CACHE.mkdir(parents=True, exist_ok=True)
    block = get(k, 0, 288000)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(io.BytesIO(block)) as h:
            a = h[0].header
            sci = h["SCI"]
            b = sci.header
            assert a["TELESCOP"] == ("HST" if k in HST else "JWST")
            assert b["BITPIX"] == -32
            return a, b, sci.fileinfo()["datLoc"]


def report(k):
    a, b, start = header(k)
    w = WCS(b)
    print(
        k,
        start,
        b["NAXIS1"],
        b["NAXIS2"],
        w.all_world2pix([CENTER], 0),
        w.pixel_scale_matrix * 3600,
        {
            j: a.get(j, b.get(j))
            for j in [
                "EXPSTART",
                "EXPEND",
                "MJD-BEG",
                "MJD-END",
                "BUNIT",
                "FILTER",
                "PUPIL",
            ]
        },
        flush=True,
    )


def stamp(k):
    a, b, loc = header(k)
    w = WCS(b).celestial
    nx, ny = b["NAXIS1"], b["NAXIS2"]
    scale = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    cx, cy = w.all_world2pix([CENTER], 0)[0]
    assert 0 < cx < nx and 0 < cy < ny and 0.02 < scale < 0.15
    half = int(np.ceil(31 / scale)) + 5
    ya, yb = max(0, int(cy) - half), min(ny, int(cy) + half + 1)
    xa, xb = max(0, int(cx) - half), min(nx, int(cx) + half + 1)
    stride = max(1, (48000000 // 4) // nx)
    cut = []
    for y in range(ya, yb, stride):
        nr = min(stride, yb - y)
        block = get(k, loc + 4 * nx * y, 4 * nx * nr)
        cut.append(np.frombuffer(block, ">f4").reshape(nr, nx)[:, xa:xb].copy())
    data = np.vstack(cut)
    digest = hashlib.sha256(data.astype(">f4").tobytes()).hexdigest()
    return data, np.array([cx - xa, cy - ya]), w.pixel_scale_matrix * 3600, digest, a


def locate(k):
    data, ref, matrix, _digest, _h = stamp(k)
    iy, ix = np.indices(data.shape)
    east, north = (
        matrix @ np.array([ix - ref[0], iy - ref[1]]).reshape(2, -1)
    ).reshape(2, *ix.shape)
    r = np.hypot(east, north)
    inside = r < 1.3
    print(
        k,
        "flux",
        np.nanpercentile(data[r < 19], [1, 50, 95, 99.95, 100]),
        "peak/zero",
        np.nanmax(data[inside]),
        (np.isnan(data[inside]) | (data[inside] == 0)).sum(),
        flush=True,
    )
    for rr in [0.45, 0.9, 1.25]:
        z = (r < rr) & np.isfinite(data)
        v = data[z]
        f = np.maximum(v - np.nanmedian(data[(r > 1.3) & (r < 2)]), 0)
        print(
            k,
            rr,
            np.round([np.average(m[z], weights=f) for m in (east, north)], 3),
            np.round([m[z][np.argmax(v)] for m in (east, north)], 3),
            flush=True,
        )


def cut(k):
    data, ref, matrix, digest, h = stamp(k)
    # Reduce native pixels onto a tangent grid with east left and north up.
    # The ±21.6 arcsec field includes both outer wings and their off-shadow backgrounds.
    axis = np.arange(-180, 181) * 0.12
    n, e = np.meshgrid(axis, -axis, indexing="ij")
    ix, iy = np.linalg.inv(matrix) @ np.stack((e.ravel(), n.ravel())) + ref[:, None]
    from scipy.ndimage import gaussian_filter

    blur = 0.07 / np.sqrt(abs(np.linalg.det(matrix)))
    valid = np.isfinite(data) & (data != 0)

    def sample(x):
        return map_coordinates(
            gaussian_filter(x.astype(float), blur),
            [iy, ix],
            order=1,
            mode="constant",
            cval=0,
        ).reshape(n.shape)

    cov = sample(valid)
    raw = sample(np.where(valid, data, 0))
    image = np.divide(raw, cov, out=np.full_like(raw, np.nan), where=cov > 0.97)
    scale = float(np.nanmedian(abs(image)))
    assert scale > 0
    packed = np.where(
        np.isfinite(image), np.rint(1800 * np.arcsinh(image / scale)), -32768
    )
    assert packed.min() >= -32768 and packed.max() < 32767
    return packed.astype("<i2"), [
        k,
        uri(k),
        h.get("EXPSTART", h.get("MJD-BEG")),
        h.get("EXPEND", h.get("MJD-END")),
        scale,
        digest,
    ]


def export(phases, check=False):
    import csv

    frames = {}
    rows = []
    for phase in phases:
        for k in PHASES[phase]:
            frames[k], row = cut(k)
            print(row[:5], flush=True)
            rows.append(row)
    cols = ["label", "uri", "start_mjd", "end_mjd", "scale", "native_sha256"]
    if check:
        with np.load("shadow.npz") as f:
            assert set(frames) == set(f.files)
            for key, value in frames.items():
                np.testing.assert_array_equal(value, f[key])
        with open("images.csv", newline="") as f:
            prior = list(csv.reader(f))
        assert prior[0] == cols
        for a, b in zip(prior[1:], rows, strict=True):
            assert a[:2] == b[:2] and a[-1] == b[-1]
            np.testing.assert_allclose(np.array(a[2:-1], float), b[2:-1], rtol=1e-10)
    else:
        np.savez_compressed("shadow.npz", **frames)
        with open("images.csv", "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(cols)
            w.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--through", choices=PHASES, default="other")
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    export(list(PHASES)[: list(PHASES).index(a.through) + 1], a.check)
