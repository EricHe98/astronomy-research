"""Place HST exposures on a common tangent plane. North and east increase with row and column."""

import json
import sys
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import map_coordinates

from echo import xx, yy
from obtain import CAL, GROUPS, C, digest

RA, DEC = 148.9255833333, 69.67388888889


def warp(h, good_bits=0):
    # Expand the full distorted WCS on a 0.32 arcsec grid, then interpolate it.
    t = np.linspace(-12, 12, 76)
    x, y = np.meshgrid(t, t)
    # The guide-star solution in visit 05 misses by ~8 arcsec. Center the
    # working grid approximately before cross-correlation and affine refinement.
    east, north = {"ici205": (4.08, 7.20), "icu002": (0.24, 1.36)}.get(
        h[0].header["ROOTNAME"].lower()[:6], (0.0, 0.0)
    )
    ra = RA + (x + east) / (3600 * np.cos(np.deg2rad(DEC)))
    dec = DEC + (y + north) / 3600
    for ext in h:
        if ext.name != "SCI":
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            w = WCS(ext.header, h)
        px, py = w.all_world2pix(RA, DEC, 0)
        if 0 < px < ext.header["NAXIS1"] and 0 < py < ext.header["NAXIS2"]:
            break
    else:
        raise ValueError("Site outside both chips")
    u, v = w.all_world2pix(ra, dec, 0)

    def expand(a):
        return RectBivariateSpline(t, t, a)(yy[:, 0], xx[0, :])

    u, v = expand(u), expand(v)
    x0 = max(0, int(u.min()) - 8)
    y0 = max(0, int(v.min()) - 8)
    keep = np.s_[y0 : int(v.max()) + 9, x0 : int(u.max()) + 9]
    k = ext.header["EXTVER"]
    a = ext.data[keep].astype(float)
    q = h["DQ", k].data[keep]
    assert ext.header["BUNIT"] == "ELECTRONS"
    # Zero retains the original masks. 80 admits stable warm/hot flags, 336 also permits bit 256.
    good = ((q.astype(np.int64) & ~good_bits) == 0) & np.isfinite(a)
    # Mark any invalid bilinear corner bad. No cubic overshoot at chip edges.
    coords = [v - y0, u - x0]
    use = map_coordinates(good.astype(float), coords, order=1) > 1 - 1e-8
    pix = map_coordinates(np.where(good, a, 0), coords, order=1)
    prim = h[0].header
    duration = prim["EXPTIME"]
    scale = 0.05 if prim["INSTRUME"] == "ACS" else 0.03962
    f = ext.header["PHOTFLAM"]
    rate = np.where(use, pix * f * 1e18 / (duration * scale**2), np.nan)
    info = {
        "mjd": prim["EXPSTART"],
        "duration": duration,
        "east": east,
        "north": north,
        "angle": prim["PA_V3"],
        "x": float(px),
        "y": float(py),
        "chip": ext.header["CCDCHIP"],
        "photflam": f,
    }
    return rate, info


def prepare(root):
    path = C / (root + "_flc.fits")
    out = C / (
        root + ("_coarse.npz" if root.startswith(("ici205", "icu002")) else "_grid.npz")
    )
    if not out.exists():
        with fits.open(path, memmap=False) as h:
            assert h[0].header["ROOTNAME"].lower() == root
            a, r = warp(h)
        r.update(root=root, sha256=digest(path))
        np.savez_compressed(
            out, rate=a.astype("f4"), row=json.dumps(r, allow_nan=False)
        )
    with np.load(out) as f:
        return f["rate"].astype(float), json.loads(f["row"].item())


if __name__ == "__main__":
    for g in CAL if sys.argv[1:] == ["training"] else sys.argv[1:]:
        for root in GROUPS[g]:
            a, r = prepare(root)
            print(
                g,
                root,
                np.isfinite(a).mean().round(3),
                np.round(np.nanpercentile(a, [50, 99.9, 100]), 1),
                flush=True,
            )
