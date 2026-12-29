"""Obtain Webb mosaics with pinned identifiers and range validation."""

import hashlib
import io
import time
import warnings

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

from pathlib import Path
from scipy.ndimage import gaussian_filter

C = Path(__file__).resolve().parents[3] / "data/cache/fomalhaut-native"
URL = "https://mast.stsci.edu/api/v0.1/Download/file/"
from .recheck import W25, W26


def chunk(name, start, n):
    import requests

    path = C / (name + (".head" if start == 0 else f".{start}-{n}.bin"))
    if not path.exists():
        for i in range(4):
            try:
                r = requests.get(
                    URL,
                    params={"uri": "mast:JWST/product/" + name + ".fits"},
                    headers={"Range": f"bytes={start}-{start + n - 1}"},
                    timeout=(18, 120),
                )
                r.raise_for_status()
                assert (
                    r.status_code == 206
                    and r.headers["Content-Range"].startswith(f"bytes {start}-{start + n - 1}/")
                    and len(r.content) == n
                )
                path.write_bytes(r.content)
                break
            except (AssertionError, requests.RequestException) as e:
                print(name, start, str(e)[:110], flush=True)
                if i == 3:
                    raise
                time.sleep(3 * 2**i)
    assert path.stat().st_size == n
    return path.read_bytes()


def plane(name):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(io.BytesIO(chunk(name, 0, 288000))) as h:
            hdr = h[0].header
            assert hdr["FILENAME"] == name + ".fits"
            sci = h["SCI"]
            w = WCS(sci.header)
            y, x = sci.shape
            off = sci.fileinfo()["datLoc"]
            assert sci.header["BITPIX"] == -32 and sci.header.get("BSCALE", 1) == 1
            epoch = sci.header["MJD-AVG"]
    n = x * y * 4
    step = 32000000
    data = b"".join(chunk(name, off + i, min(step, n - i)) for i in range(0, n, step))
    return (
        np.frombuffer(data, dtype=">f4").reshape(y, x).astype(float),
        w,
        epoch,
        hashlib.sha256(data).hexdigest(),
    )


def mosaic(j, band="f090w"):
    assert j in (1, 2, 3, 4, 5, 6, 7, 8, 102)
    if j == 102:
        assert band in ("f090w", "f360m")
    p = 12578 if j == 102 else 9079
    return f"jw{p:05}-o{j % 100:03}_t001_nircam_clear-{band}_i2d"


def calname(j, k=1, det=1):
    return ("jw12578002" if j == 102 else f"jw09079{j:03d}") + f"001_02101_{k:05}_nrcb{det}_cal"


def calh(n):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(io.BytesIO(chunk(n, 0, 288000))) as h:
            assert h[0].header["FILENAME"] == n + ".fits"
            s = h["SCI"]
            assert (
                s.shape == (2048, 2048)
                and s.header["BITPIX"] == -32
                and s.header["BUNIT"] == "MJy/sr"
            )
            w = WCS(s.header, relax=True)
            off = s.fileinfo()["datLoc"]
            t = s.header.get("MJD-AVG", h[0].header["EXPSTART"])
    return w, t, off


def fom(mjd):
    # van Leeuwen 2007 re-reduction. Add annual parallax explicitly
    # to the barycentric position. Earth versus L2 <=~1.6 mas.
    t = Time(mjd, format="mjd")
    c = SkyCoord(
        344.41177299 * u.deg,
        -29.62183680 * u.deg,
        distance=1000 / 129.81 * u.pc,
        pm_ra_cosdec=328.95 * u.mas / u.yr,
        pm_dec=-164.67 * u.mas / u.yr,
        radial_velocity=6.5 * u.km / u.s,
        obstime=Time(1991.25, format="jyear"),
    )
    p = c.apply_space_motion(new_obstime=t).cartesian.xyz.to_value(u.au) - get_body_barycentric(
        "earth", t
    ).xyz.to_value(u.au)
    return np.array(
        [
            np.rad2deg(np.arctan2(p[1], p[0])) % 360,
            np.rad2deg(np.arcsin(p[2] / np.linalg.norm(p))),
        ]
    )


def cal(j, k=1):
    name = calname(j, k)
    w, t, off = calh(name)
    a = (
        np.frombuffer(chunk(name, off, 2048 * 2048 * 4), dtype=">f4")
        .reshape(2048, 2048)
        .astype(float)
    )
    return a, w, t


def getpatch(j, k):
    name = calname(j, k)
    w, t, off = calh(name)
    if j >= 7:
        a = cal(j, k)[0]
        tile = a[:380, 1300:1950]
        ref = a[1350:1800, :650]
    else:

        def strip(lo, hi):
            b = chunk(name, off + 8192 * lo, (hi - lo) * 8192)
            return np.frombuffer(b, dtype=">f4").reshape(-1, 2048).astype(float)

        tile = strip(0, 380)[:, 1300:1950]
        ref = strip(1350, 1800)[:, :650]
    g = np.array([344.39760874883, -29.60973557482]) + np.array(
        [7.255 / 0.869, 0.681]
    ) / 3600000 * ((t - 57388.5) / 365.25)
    anchor = w.all_world2pix([g], 0)[0] - [0, 1350]
    y, x = np.rint(anchor[::-1]).astype(int)
    patch = ref[y - 10 : y + 11, x - 10 : x + 11]
    patch = patch - np.nanmedian(patch)
    i, l = np.mgrid[-10:11, -10:11]
    ix, iy = np.unravel_index(np.nanargmax(patch), patch.shape)[::-1]
    x0, y0 = ix - 10, iy - 10
    for _ in range(10):
        wt = np.maximum(np.nan_to_num(patch), 0) * np.exp(
            -((i - y0) ** 2 + (l - x0) ** 2) / (2 * 1.5**2)
        )
        x0 = (l * wt).sum() / wt.sum()
        y0 = (i * wt).sum() / wt.sum()
    shift = np.array([x + x0, y + y0]) - anchor
    return tile, shift, patch, w, t


def extract(j):
    data = [getpatch(j, k) for k in range(1, 6)]
    shift = np.median([e[1] for e in data], axis=0)
    # center on forecast, preserve detector samples. For nearby positions compute transformation matrix.
    where = W26 if j == 102 else W25
    pts = []
    maps = []
    matrix = []
    for a, s, _, w, t in data:
        world = (
            fom(t)
            + (where + np.array([[0.0, 0.0], [100.0, 0.0], [0.0, 100.0]]))
            / [np.cos(np.deg2rad(29.6234)), 1]
            / 3600000
        )
        xy = w.all_world2pix(world, 0) + shift - [1300, 0]
        pts.append(xy[0])
        matrix.append((xy[1:] - xy[0]).T / 100)
        maps.append(a)
    return (
        np.array(maps),
        np.array(pts),
        np.mean(matrix, axis=0),
        np.array([e[1] for e in data]),
        np.array([e[2] for e in data]),
    )


def window(j):
    f = C / f"web-{j}.npz"
    if not f.exists():
        a, xy, m, s, ref = extract(j)
        np.savez(f, a=a, xy=xy, m=m, shifts=s, anchor=ref)
    with np.load(f) as h:
        return h["a"], h["xy"], h["m"]


def quality():
    """DQ on both sets of native 7x7 fit footprints, including the opposite roll."""
    from .inject import JS

    hashes = {}
    flags = []
    # One range per calibrated file spanning DQ header + first 106 detector rows.
    span = ((2048**2 * 4 + 2879) // 2880) * 2880
    y, x = np.mgrid[-3:4, -3:4]
    for j in JS[:8]:
        sibling = j + 1 if j % 2 else j - 1
        xy = np.rint(np.stack([window(j)[1], window(sibling)[1]])).astype(int)
        group = []
        for k in range(1, 6):
            name = calname(j, k)
            offset = calh(name)[2] + 2 * span + 2880
            n = 2880 + 106 * 8192
            raw = chunk(name, offset, n)
            h = fits.Header.fromstring(raw[:2880])
            assert h["EXTNAME"] == "DQ" and h["BZERO"] == 2**31 and h["BSCALE"] == 1
            assert (
                h["NAXIS1"] == h["NAXIS2"] == 2048
                and h["BITPIX"] == 32
                and len(h.tostring()) == 2880
            )
            hashes[f"{name}.{offset}-{n}.bin"] = hashlib.sha256(raw).hexdigest()
            dq = np.frombuffer(raw, dtype=">u4", offset=2880).reshape(106, 2048) ^ np.uint32(2**31)
            u, v = xy[:, k - 1, :, None, None].transpose(1, 0, 2, 3)
            assert (v >= 3).all() and (v + 3 < 106).all()
            group.append(dq[v + y, 1300 + u + x])
        flags.append(group)
    return np.asarray(flags), hashes


def blur(a, s):
    valid = np.isfinite(a)
    h = gaussian_filter(valid.astype(float), s)
    b = gaussian_filter(np.where(valid, a, 0.0), s)
    return np.where(h > 0.15, b / np.maximum(h, 0.15), np.nan)
