"""Full-spectrum template matching against labelled DESI spectra.

Window integrals can't tell a Type Ia's silicon troughs from helium emission,
because both put flux where the windows look. The whole shape can. Templates
come from DESI itself — known supernovae, strong active nuclei, quiet
galaxies — plus the real TDE spectra used for injections, so the instrument
and the fiber match throughout.

Each spectrum gets binned to a common rest grid, divided by a heavily
smoothed version of itself to remove the host's overall colour, and then
compared with every template by weighted correlation.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.ndimage import median_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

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


def correlate(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 120:
        return np.nan
    x, y = a[m] - np.nanmean(a[m]), b[m] - np.nanmean(b[m])
    denom = np.sqrt(np.sum(x ** 2) * np.sum(y ** 2))
    return float(np.sum(x * y) / denom) if denom else np.nan


def best_matches(r, templates):
    """templates: dict label -> list of shapes. Returns best and median per label."""
    out = {}
    for label, shapes in templates.items():
        vals = [correlate(r, s) for s in shapes if s is not None]
        vals = [v for v in vals if np.isfinite(v)]
        if vals:
            out[f"corr_{label}"] = float(np.max(vals))
            out[f"corr_{label}_med"] = float(np.median(vals))
    return out
