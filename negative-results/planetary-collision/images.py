"""Rebuild the 2014–24 visit maps and control stacks from public NEOWISE L1b images."""

import io
import time
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS

from followup import DEC, RA, C

warnings.filterwarnings("ignore", category=Warning, module="astropy")


def sample():
    a = pd.read_csv(
        C / "neo.csv", dtype={"cc_flags": str, "moon_masked": str}
    ).sort_values("mjd")
    a = a[
        (a.qual_frame > 0)
        & (a.cc_flags == "0000")
        & (a.moon_masked == "00")
        & (a.ph_qual == "AA")
        & (a.w1sat == 0)
        & (a.w2sat == 0)
    ]
    return a


def grab(t):
    r, b = t
    s = r.scan_id
    f = str(r.frame_num).zfill(3)
    stem = f"{s}{f}-w{b}-int-1b.fits"
    out = C / stem
    if out.exists():
        return
    url = f"https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/images/p1bm_frm/{s[-2:]}/{s}/{f}/{stem}"
    for n in range(4):
        try:
            q = requests.get(url, timeout=(12, 65))
            q.raise_for_status()
            with fits.open(io.BytesIO(q.content)) as h:
                data = h[0].data
                hdr = h[0].header
                w = WCS(hdr)
                assert abs(hdr["MJD_OBS"] - r.mjd) < 0.002
                stamp = Cutout2D(
                    data,
                    w.all_world2pix([[RA, DEC]], 0)[0],
                    (301, 301),
                    wcs=w,
                    mode="trim",
                )
                hdr.update(stamp.wcs.to_header(relax=True))
                fits.writeto(out, stamp.data, hdr, overwrite=True)
            print(stem, flush=True)
            return
        except (requests.RequestException, OSError) as e:
            print("retry", stem, str(e)[:92], flush=True)
            time.sleep(1 + n * 2)
    print("missing", stem)


from scipy.ndimage import map_coordinates
from scipy.spatial.distance import cdist


def refs():
    w = pd.read_csv(C / "allwise.csv", dtype={"cc_flags": str}).sort_values(
        "designation"
    )
    xy = w[["ra", "dec"]].values
    d = (
        cdist(xy, xy, metric="seuclidean", V=[1 / np.cos(np.deg2rad(DEC)) ** 2, 1])
        * 3600
    )
    good = (w.w2mpro < 12.25) & (w.w1mpro > 8) & (w.nb == 1) & (w.cc_flags == "0000")
    # Reject nearby catalogued companions within 16 arcsec and 3 mag.
    isolate = (
        np.sum(
            (d < 16) & (w.w2mpro.values[None, :] < w.w2mpro.values[:, None] + 3), axis=1
        )
        == 1
    )
    return w[good & isolate].reset_index(drop=True)


def cubic(data, y, x):
    """Sensitivity only. Keys convolution (a=-1/2), all 16 pixels required."""
    # Local polynomial weights avoid the nonlocal spline prefilter.
    def basis(t):
        return (-0.5*t*(1-t)**2, 1-2.5*t*t+1.5*t**3,
                0.5*t+2*t*t-1.5*t**3, -0.5*t*t*(1-t))

    i, j = np.floor(y).astype(int), np.floor(x).astype(int)
    assert i.min() >= 1 and j.min() >= 1
    assert i.max()+2 < data.shape[0] and j.max()+2 < data.shape[1]
    out = np.zeros_like(y)
    for a, wy in enumerate(basis(y-i), -1):
        for b, wx in enumerate(basis(x-j), -1):
            out += wy * wx * data[i+a, j+b]  # NaNs propagate even at zero weight
    return out


def measure(path, w, *, sensitivity=False):
    data, h = fits.getdata(path, header=True)
    ww = WCS(h)
    sky = np.array([[RA, DEC], *w[["ra", "dec"]].values])
    x, y = ww.all_world2pix(sky, 0).T
    valid = (x > 11) & (y > 11) & (x < data.shape[1] - 12) & (y < data.shape[0] - 12)
    if not valid[0] or valid.sum() < 5:
        return None
    # Use the same detector translation for both members of the blend.
    yy, xx = np.mgrid[-9:10, -9:10]

    def cut(i):
        U, V = int(round(x[i])), int(round(y[i]))
        r = np.hypot(xx + U - x[i], yy + V - y[i])
        m = data[yy + V, xx + U].astype(float)
        z = m - np.nanmedian(m[(r > 6) & (r < 9)])
        a = np.where(r < 3.8, z, 0)
        if np.any(~np.isfinite(z) & (r < 2.2)):
            return np.nan, np.nan, np.nan
        a = np.nan_to_num(a)
        f = a.sum()
        return (a * (xx + U - x[i])).sum() / f, (a * (yy + V - y[i])).sum() / f, f

    ids = np.where(valid)[0]
    dx, dy, f = np.array([cut(i) for i in ids]).T
    f = f * 10 ** (-0.4 * h["MAGZP"]) * 1e4
    cat = 10 ** (-0.4 * (w["w" + path.name[11] + "mpro"].values[ids[1:] - 1] - 10))
    if np.isfinite(f[1:]).sum() < 3:
        return None
    scale = np.nanmedian(f[1:] / cat)
    off = np.nanmedian(np.c_[dx, dy][1:], axis=0)
    if not np.isfinite(scale) or not 0.6 < scale < 1.3 or np.linalg.norm(off) > 0.65:
        return None
    # Common north-up, east-right sky grid. Keep raw instrumental flux ratios.
    yy, xx = np.mgrid[-10:11, -10:11]
    ra = sky[ids, 0, None, None] + xx * 1.375 / (3600 * np.cos(np.deg2rad(DEC)))
    dec = sky[ids, 1, None, None] + yy * 1.375 / 3600
    X, Y = ww.all_world2pix(ra, dec, 0)
    # Never treat flagged detector samples as zero-flux measurements.
    validpix = np.isfinite(data)
    grid = [Y + off[1], X + off[0]]
    # Both arrays use the same bilinear stencil. No spline prefilter can
    # spread a masked sample beyond the four bracketing detector pixels.
    if sensitivity:
        m = cubic(np.where(validpix, data, np.nan), *grid)
    else:
        m = map_coordinates(np.where(validpix, data, 0.0), grid, order=1)
        masked = map_coordinates((~validpix).astype(float), grid, order=1, cval=1.0)
        m[masked > 0] = np.nan
    sky_ring = m[:, np.hypot(xx, yy) > 9]
    usable = np.isfinite(sky_ring).any(axis=1)
    m[~usable] = np.nan
    m[usable] -= np.nanmedian(sky_ring[usable], axis=1)[:, None, None]
    out = np.full((len(w) + 1, 21, 21), np.nan)
    out[ids] = m * 10 ** (-0.4 * (h["MAGZP"] - 10)) / scale
    return out


def export(a, *, sensitivity=False):
    w = refs()
    print(w.designation.to_list(), flush=True)
    maps = []
    counts = []
    meta = []
    frames = []
    for i, g in a.groupby((a.mjd.diff() > 30).cumsum()):
        for b in (1, 2):
            crops = []
            names = []
            for r in g.itertuples():
                stem = f"{r.scan_id}{r.frame_num:03d}-w{b}-int-1b.fits"
                if not (C / stem).exists():
                    raise FileNotFoundError(stem)
                m = measure(C / stem, w, sensitivity=sensitivity)
                if m is not None:
                    crops.append(m)
                    names.append(stem[:9])
            print(i, b, len(crops), flush=True)
            assert len(crops) >= 5
            counts.append(np.isfinite(np.array(crops)[:, :, 10, 10]).sum(axis=0))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                maps.append(np.nanmedian(crops, axis=0))
            frames.append(",".join(names))
            meta.append((g.mjd.median(), b, len(g)))
    np.savez_compressed(
        C / "sensitivity.npz" if sensitivity else "visits.npz",
        maps=np.array(maps, dtype="float32"),
        counts=counts,
        meta=meta,
        frames=frames,
        controls=w.designation.to_numpy(dtype="U"),
        mags=w[["w1mpro", "w2mpro"]].values,
    )


def bundle_sensitivity():
    # Keep the alternative visit fits and four localizations. Full sensitivity
    # stamps can be regenerated from the same frames and stay in the cache.
    from verify import fit_visits, diffs

    df, stacks = fit_visits(C / "sensitivity.npz")
    changes, _ = diffs(df, stacks)
    with np.load("visits.npz") as f:
        arrays = dict(f)
    arrays.update(cubic_fits=df.to_numpy(), cubic_names=np.array(df.columns, dtype="U"),
                  cubic_offsets=changes[:, 4:6])
    np.savez_compressed("visits.npz", **arrays)


if __name__ == "__main__":
    a = sample()
    with ThreadPoolExecutor(6) as pool:
        list(pool.map(grab, [(r, b) for r in a.itertuples() for b in (1, 2)]))
    export(a)
    export(a, sensitivity=True)
    bundle_sensitivity()
