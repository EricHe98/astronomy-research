"""Full-spectrum template matching against labelled DESI spectra.

Window integrals can't tell a Type Ia's silicon troughs from helium emission,
because both put flux where the windows look. The whole shape can. Templates
come from DESI itself, as known supernovae and disruptions, plus the real
TDE spectra used for injections.

Each spectrum gets binned to a common rest grid and divided by a heavily
smoothed version of itself, which removes the host's overall colour.
classify.py does the fitting.
"""
import os

import numpy as np
from scipy.ndimage import median_filter

GRID = np.arange(3800, 7000, 10.0)


def shape(wave, flux, ivar, mask, z):
    w = np.asarray(wave, float) / (1 + z)
    ok = (ivar > 0) & (mask == 0) & np.isfinite(flux)
    if ok.sum() < 500:
        return None
    idx = np.digitize(w[ok], GRID)
    y = np.full(len(GRID), np.nan)
    f = np.asarray(flux, float)[ok]
    for i in range(1, len(GRID)):
        k = idx == i
        if k.sum() >= 3:
            y[i - 1] = np.median(f[k])
    good = np.isfinite(y)
    if good.sum() < 150:
        return None
    y[~good] = np.interp(GRID[~good], GRID[good], y[good])
    smooth = median_filter(y, size=51, mode="nearest")
    smooth[np.abs(smooth) < 1e-6] = np.nan
    r = y / smooth - 1.0
    r[~good] = np.nan
    return r


def template_shape(rel, z, root):
    d = np.loadtxt(os.path.join(root, "data/raw", rel))
    w, f = d[:, 0], d[:, 1]
    return shape(w, f / 1e-17, np.ones_like(f), np.zeros_like(f), z)

