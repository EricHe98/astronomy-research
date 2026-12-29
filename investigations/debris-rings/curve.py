"""Minimal light curves and control extractions from TESS data."""

import numpy as np
from obtain import TARGET, POS, CACHE


def mad(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def pack(t, flux, quality, spacing=1 / 720):
    """Ten minute means (native 30 min for sector 4), with counts retained."""
    ok = np.isfinite(t + flux) & (quality == 0)
    t, y = t[ok], flux[ok]
    ok = abs(y - np.median(y)) < 7 * mad(y)
    t, y = t[ok], y[ok]
    i = np.rint((t - t[0]) / spacing).astype(int)
    k = i // max(1, round((10 / 1440) / spacing))
    n = np.bincount(k)
    use = n >= (1 if spacing > 0.01 else 3)
    avg = lambda a: np.bincount(k, weights=a)[use] / n[use]
    return np.column_stack([avg(t), avg(y), n[use]])


def read(sec, tic=TARGET, col="PDCSAP_FLUX", fast=False, scattered=False):
    from astropy.io import fits

    if sec == 4:
        return fullframe()
    p = CACHE / (
        f"s{sec}"
        + ("" if tic == TARGET else f"_{tic}")
        + ("fast.fits" if fast else "lc.fits")
    )
    with fits.open(p) as h:
        d = h[1].data
        f = d[col].astype(float)
        quality = d["QUALITY"]
        if scattered:
            assert col == "SAP_FLUX" and not fast
            quality = np.where(quality == 4096, 0, quality)
        return pack(
            d["TIME"],
            100 * (f / np.nanmedian(f) - 1),
            quality,
            1 / 4320 if fast else 1 / 720,
        )


def fullframe(npc=10):
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(CACHE / "s04tp.fits") as h:
        w = WCS(h[2].header)
        a, b = w.world_to_pixel_values(*POS)
        assert np.hypot(a - 10, b - 10) < 0.4
        d = h[1].data
        t = d["TIME"].astype(float)
        f = d["FLUX"].astype(float)
        valid = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(f).all(axis=(1, 2))
        t, f = t[valid], f[valid]
    v, u = np.indices(f.shape[1:])
    ann = f[:, np.hypot(u - a, v - b) > 3]
    y = f[:, 10, 10] - np.median(ann, axis=1)
    centered = ann - np.median(ann, axis=0)
    x = np.linalg.svd(
        centered / np.maximum(0.1, np.median(abs(centered), axis=0)),
        full_matrices=False,
    )[0][:, :npc]
    base = np.column_stack([np.ones(len(t)), x])
    y -= base @ np.linalg.lstsq(base, y, rcond=None)[0]
    return pack(t, y, np.zeros(len(t)), 1 / 48)
