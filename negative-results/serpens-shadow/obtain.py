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
TILES = {
    f"tile{v}{e}": f"jw0161100200{v}_02103_0000{e}_nrc{d}4_i2d.fits"
    for v, d, nn in [(1, "b", [3, 4]), (2, "a", [1, 2, 3, 6])]
    for e in nn
}
PHASES = {
    "hst": list(HST),
    "primary": ["23f210m", "25f210m"],
    "red": ["23f360m", "24f360m", "25f360m"],
    "other": ["23f140m", "24f200w", "25f162m", "24f212n"],
}


def uri(k):
    if k.endswith("_crf.fits"):
        return "mast:JWST/product/" + k
    if k in TILES:
        return "mast:JWST/product/" + TILES[k]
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


def tile(k):
    # The 2023 stack includes two disjoint visits. Trace the native
    # coverage of the three apertures separately in each contributing image.
    from measure import sectors

    a, b, start = header(k)
    mat = WCS(b).celestial
    nx, ny = b["NAXIS1"], b["NAXIS2"]
    angle = np.deg2rad(np.arange(175, 230.1, 0.25))
    r = np.arange(5.05, 19.05, 0.1)[:, None]
    # Freeze the 2023 F210M mosaic light center, including for frames in
    # which the star itself is off silicon.
    px, py = mat.all_world2pix(
        CENTER[0] + (0.118 + r * np.sin(angle)) / 3599.15,
        CENTER[1] + (-0.119 + r * np.cos(angle)) / 3600,
        0,
    )
    lo = max(0, int(py.min()) - 4)
    hi = min(ny, int(py.max()) + 6)
    block = get(k, start + 4 * nx * lo, 4 * nx * (hi - lo))
    crop = np.frombuffer(block, ">f4").reshape(hi - lo, nx)
    sampled = map_coordinates(crop, [py - lo, px], order=1, cval=np.nan)
    sampled[sampled == 0] = np.nan
    # Delay compression until each sector has been measured on native pixels.
    return sectors(sampled.astype(float)), [
        k,
        uri(k),
        a["EXPSTART"],
        a["EXPEND"],
        1.0,
        hashlib.sha256(block).hexdigest(),
    ]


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
    if "primary" in phases:
        for k in TILES:
            frames[k], row = tile(k)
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


def contributing(k):
    """Read the F210M association, then test CRF footprints near the central star."""
    _, h, loc = header(k)
    for ext in ("ERR", "CON", "WHT", "VAR_POISSON", "VAR_RNOISE", "VAR_FLAT", "HDRTAB"):
        n = (
            abs(h["BITPIX"])
            // 8
            * int(np.prod([h[f"NAXIS{i + 1}"] for i in range(h["NAXIS"])]))
        )
        start = loc + ((n + 2879) // 2880) * 2880
        f = io.BytesIO(get(k, start, 115200))
        h = fits.Header.fromfile(f)
        assert h["EXTNAME"] == ext
        loc = start + f.tell()
    size = h["NAXIS1"] * h["NAXIS2"]
    table = (
        fits.PrimaryHDU().header.tostring().encode()
        + f.getvalue()[: f.tell()]
        + get(k, loc, size)
        + b" " * ((-size) % 2880)
    )
    with fits.open(io.BytesIO(table)) as z:
        q = z[1].data
        # NIRCam short-wave chip half-diagonal ~46 arcsec, sector reaches 18 arcsec.
        near = 3600 * np.hypot(q["CRVAL1"] - CENTER[0], q["CRVAL2"] - CENTER[1]) < 70
        assert len(q) == (96 if k == "23f210m" else 48)
        return list(q["FILENAME"][near])


def sector_frame(name):
    """Strict bilinear F210M samples on individual detector frames."""
    a, h, loc = header(name)
    assert a["FILENAME"] == name and a["FILTER"] == "F210M" and h["BUNIT"] == "MJy/sr"
    early = name.startswith("jw01611")
    u, v = (0.118, -0.119) if early else (0.137, -0.138)
    theta = np.deg2rad(
        np.array([180, 190, 202, 214])[:, None, None] + np.arange(-3.0, 3.01, 0.25)
    )
    r = np.arange(12.05, 18.0, 0.1)[None, :, None]
    x, y = WCS(h, fix=False).all_world2pix(
        CENTER[0] + (u + r * np.sin(theta)) / 3599.15,
        CENTER[1] + (v + r * np.cos(theta)) / 3600,
        0,
    )
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    hit = (x >= 0) & (y >= 0) & (x < nx - 1) & (y < ny - 1)
    if not hit.any():
        return None
    lo = max(0, int(y[hit].min()) - 2)
    hi = min(ny, int(y[hit].max()) + 4)

    def rows(off, kind):
        raw = get(name, off + 4 * nx * lo, 4 * nx * (hi - lo))
        return np.frombuffer(raw, kind).reshape(-1, nx)

    im = rows(loc, ">f4")
    for ext in ("ERR", "DQ"):
        start = loc + 2880 * ((nx * ny * 4 + 2879) // 2880)
        buf = io.BytesIO(get(name, start, 14400))
        tab = fits.Header.fromfile(buf)
        assert (tab["EXTNAME"], tab["NAXIS1"], tab["NAXIS2"], abs(tab["BITPIX"])) == (
            ext,
            nx,
            ny,
            32,
        )
        loc = start + buf.tell()
    assert tab["BITPIX"] == 32 and tab["BZERO"] == 2**31 and tab["BSCALE"] == 1
    dq = rows(loc, ">u4")
    good = (dq == np.uint32(2**31)) & np.isfinite(im)
    coords = [y - lo, x]
    keep = map_coordinates(good.astype(float), coords, order=1) > 1 - 1e-9
    phot = map_coordinates(np.where(good, im, 0.0), coords, order=1)
    print(name, int(keep.sum()), flush=True)
    digest = hashlib.sha256(im.tobytes() + dq.tobytes()).hexdigest()
    return (
        name,
        a["EXPSTART"],
        digest,
        np.where(keep, phot, np.nan).reshape(4, 6, 10, 25),
    )


def detectors(check):
    from concurrent.futures import ThreadPoolExecutor

    files = [fn for k in ("23f210m", "25f210m") for fn in contributing(k)]
    with ThreadPoolExecutor(2) as workers:
        rows = [v for v in workers.map(sector_frame, files) if v is not None]
    data = dict(
        zip(
            ("filename", "mjd", "sha", "rays"),
            map(np.asarray, zip(*rows, strict=True)),
            strict=True,
        )
    )
    if check:
        with np.load("frames.npz") as saved:
            for key, v in data.items():
                if key == "rays":
                    np.testing.assert_allclose(
                        saved[key], v, atol=1e-4, rtol=1e-5, equal_nan=True
                    )
                else:
                    np.testing.assert_array_equal(saved[key], v)
        print("F210M detector sectors agree")
    else:
        with open("frames.npz", "xb") as out:
            np.savez_compressed(out, **data)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--through", choices=PHASES, default="other")
    p.add_argument("--check", action="store_true")
    p.add_argument("--detectors", action="store_true")
    a = p.parse_args()
    if a.detectors:
        detectors(a.check)
    else:
        export(list(PHASES)[: list(PHASES).index(a.through) + 1], a.check)
