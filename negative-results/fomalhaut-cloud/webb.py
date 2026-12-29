"""Read central strips of public NIRCam i2d SCI extensions over HTTP byte ranges."""

import time
import warnings

import numpy as np
import requests
import scipy.ndimage as ndi
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

from stis import C

star = SkyCoord(344.415377, -29.623404, unit="deg")


def wcs(f):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(f) as h:
            hdr = h[1].header
            assert (
                h[0].header["FILENAME"] + ".head" == f.name
                and hdr["BITPIX"] == -32
                and hdr["BUNIT"] == "MJy/sr"
            )
            return WCS(hdr), h[1].fileinfo()["datLoc"], (hdr["NAXIS2"], hdr["NAXIS1"])


def get(name, i, last):
    for n in range(4):
        try:
            r = requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file/",
                params={"uri": "mast:JWST/product/" + name},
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
    r = int(25 / sc)
    a, b = max(0, int(y) - r), min(ny, int(y) + r)
    file = C / (name + ".dat")
    if not file.exists():
        buf = get(name, off + 4 * nx * a, off + 4 * nx * b - 1)
        file.write_bytes(buf)
    assert file.stat().st_size == 4 * (b - a) * nx
    im = np.memmap(file, mode="r", dtype=">f4", shape=(b - a, nx))
    return w, im, np.array([x, y - a]), a


def name(v, band="f090w"):
    return f"jw09079-o{v:03}_t001_nircam_clear-{band}_i2d.fits"


def spine(im, xy, theta, r1, r2, step=1, radius=24):
    p = np.deg2rad(theta)
    ang = np.array([[np.cos(p), np.sin(p)], [-np.sin(p), np.cos(p)]])
    t = np.arange(r1, r2, step)[:, None]
    u = np.arange(-radius, radius + 0.1, 0.5)[None, :]
    a = map_coordinates(
        im,
        [xy[1] + t * ang[0, 1] + u * ang[1, 1], xy[0] + t * ang[0, 0] + u * ang[1, 0]],
        order=1,
        mode="constant",
        cval=np.nan,
    )
    keep = np.isfinite(a).all(axis=1)
    a = a[keep]
    t = t[keep].ravel()
    w = np.maximum(a - np.percentile(a, 20, axis=1, keepdims=True), 0)
    offs = (u * w).sum(1) / np.maximum(w.sum(1), 1)
    return t, offs, ang[1]


def xygrid(x, y):
    return np.stack(np.broadcast_arrays(x, y), -1)


def sample(z, loc, order=1):
    return ndi.map_coordinates(
        z, np.moveaxis(loc[..., ::-1], -1, 0), mode="constant", order=order, cval=np.nan
    )


def grid(v, band="f090w"):
    w, z, xy, _ = read(name(v, band))
    rot = w.pixel_scale_matrix * 3600
    return z, xy, rot


def register(v, b, title=False):
    z, xy, r = grid(v, b)
    sf = np.linalg.norm(r[0]) / 0.03075
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pa = fits.getheader(C / (name(v, b) + ".head"), 1)["PA_V3"]
    diff = pa - np.degrees(np.arctan2(*r[:, 1])) % 360

    def solve(rad, lo, hi):
        h = []
        f = []
        for theta in [150, 210, 90, 270]:
            t, off, n = spine(z, xy, theta + diff, lo / sf, hi / sf, radius=rad / sf)
            if len(t) > 40:
                h.append(n)
                f.append(np.median(off))
        if len(h) < 2:
            return np.full(2, np.nan)
        return np.linalg.lstsq(h, f, rcond=None)[0]

    results = np.array(
        [
            solve(rad, lo, hi)
            for rad in [20, 29, 37]
            for lo, hi in [(300, 770), (400, 620), (610, 800)]
        ]
    )
    loc = np.nanmedian(results, axis=0)
    if title:
        print(
            v,
            b,
            np.round(xy + loc, 2),
            loc.round(2),
            (np.nanstd(results, 0) * sf).round(2),
        )
    return xy + loc, results


BANDS = {
    "f090w": (7, 8),
    "f140m": (5, 6),
    "f182m": (3, 4),
    "f210m": (1, 2),
    "f300m": (1, 2, 5, 6),
    "f360m": (3, 4, 7, 8),
}

POS = np.array([-9.630, 8.582])
J = 550
STEP = 0.03


def filt(z, s):
    return ndi.gaussian_filter(np.nan_to_num(z), s) / np.maximum(
        ndi.gaussian_filter(np.isfinite(z).astype("f"), s), 0.001
    )


def mosaic(b):
    vis = BANDS[b]
    info = []
    cut = []
    y, x = np.mgrid[-J : J + 1, -J : J + 1]
    sky = STEP * xygrid(x, y)
    for v in vis:
        z, xy, r = grid(v, b)
        c, tr = register(v, b)
        info.append(np.r_[v, c, xy, np.nanstd(tr, 0), r.ravel()])
        # Per-pixel MJy/sr -> microJy in output pixels
        k = STEP**2 * 1.0e12 / 206265**2
        patch = sample(z, sky @ np.linalg.inv(r).T + c) * k
        cut.append(np.where(np.isfinite(patch), patch - filt(patch, 4), np.nan))
    roll = np.array(cut)
    delta = []
    for i, row in enumerate(info):
        ri = row[-4:].reshape(2, 2)
        rj = info[i ^ 1][-4:].reshape(2, 2)
        u = sky @ np.linalg.inv(ri).T @ rj.T
        delta.append(roll[i] - sample(roll[i ^ 1], J + u / STEP))
    return np.stack([roll, delta]), np.array(info)


def testweb(a, loc=POS):
    from score import controls

    pts = controls()
    pts = np.vstack([loc, pts[np.linalg.norm(pts - loc, axis=1) > 0.36]]) / STEP + J
    y, x = np.mgrid[-40:41:2, -40:41:2]
    ring = xygrid(x, y)[(np.hypot(x, y) > 11) & (np.hypot(x, y) <= 40)]
    y, x = np.mgrid[-5:6, -5:6]
    points = xygrid(x, y)[np.hypot(x, y) <= 5]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        stack = np.mean(a, axis=0)
        stats = []
        for s in [1.0, 2.0]:
            smooth = np.where(np.isfinite(stack), filt(stack, s), np.nan)
            null = sample(smooth, pts[:, None] + ring)
            med = np.nanmedian(null, axis=1)
            noise = np.nanmedian(abs(null - med[:, None]), axis=1) * 1.4826
            data = sample(smooth, pts[:, None] + points)
            score = (data - med[:, None]) / noise[:, None]
            ok = (np.isfinite(null).mean(axis=1) >= 0.75) & np.isfinite(data).all(
                axis=1
            )
            stats.append(
                np.c_[score[:, len(points) // 2], score.max(1), med, noise, ok]
            )
        stats = np.stack(stats, 1)
        return stats[0], stats[1:][stats[1:, :, -1].all(axis=1)]
