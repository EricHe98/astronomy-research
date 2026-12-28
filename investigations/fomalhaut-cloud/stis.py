"""STIS acquisition, hidden-star registration and roll subtraction. Coordinates (x,y), zero based."""

import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi

C = Path("../../data/cache")
S = 0.050763
A = np.array([-9.588, 8.415])
B = np.array([-9.600, 8.525])
R = 340
Y, X = np.mgrid[-R : R + 1, -R : R + 1]
TRAIN = list(range(7, 25))


def mat(pa):
    a = np.deg2rad(pa)
    c, s = np.cos(a), np.sin(a)
    return np.array([[-c, s], [s, c]])


def spikes(im, xy, inner=156, outer=266):
    # Project both arms onto the direction transverse to each diagonal.
    arms = []
    for k in [-1, 1]:
        t = np.arange(inner, outer)
        t = np.r_[-t, t][:, None]
        s = np.arange(-10, 10.01, 0.2)[None, :]
        a = ndi.map_coordinates(
            im,
            [xy[1] + (k * t + s) / np.sqrt(2), xy[0] + (t - k * s) / np.sqrt(2)],
            order=1,
        )
        w = np.maximum(a - np.percentile(a, 20, axis=1, keepdims=True), 0)
        c = (w * s).sum(1) / np.maximum(w.sum(1), 1)
        arms.append((c[: len(t) // 2] + c[len(t) // 2 :]) * 0.5)
    return xy + np.array([[1, -1], [1, 1]]) @ np.median(arms, 1) / np.sqrt(2)


def frame(v):
    cache = C / f"orbit{v}.npz"
    if cache.exists():
        d = np.load(cache)
        return d["meta"], d["data"]
    frames = []
    meta = []
    paths = sorted(C.glob(f"oeyw{v:02}*_sx2.fits"))
    assert len(paths) == (4 if v <= 24 else 5), v
    for p in paths:
        with fits.open(p) as h:
            science = h[1].data
            hdr = h[1].header
            ex = hdr["EXPTIME"]
            xy = spikes(science, np.array([hdr["CRPIX1"], hdr["CRPIX2"]]) - 1)
            inner = spikes(science, xy, 125, 191)
            outer = spikes(science, xy, 191, 271)
            meta.append([v, hdr["ORIENTAT"], hdr["EXPSTART"], ex, *xy, *inner, *outer])
            mask = ((h["DQ"].data & ~16) != 0) | (science < 1)
            z = science / ex
            z[mask] = 0
            coord = [Y + xy[1], X + xy[0]]
            stamp = ndi.map_coordinates(z, coord, order=3)
            stamp[
                ndi.map_coordinates((~mask).astype(float), coord, order=1) < 0.999
            ] = np.nan
            frames.append(stamp)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        stack = np.stack(frames)
        center = np.nanmedian(stack, 0)
        keep = abs(stack - center) < np.maximum(0.45, 0.17 * np.sqrt(abs(center)))
        data = np.nanmean(np.where(keep, stack, np.nan), axis=0)
        data[keep.sum(0) < 2] = np.nan
    np.savez(cache, meta=meta, data=data)
    return np.array(meta), data


def hp(image, scale=4):
    ok = np.isfinite(image)
    w = ndi.gaussian_filter(ok.astype("f"), scale)
    a = ndi.gaussian_filter(np.nan_to_num(image), scale) / np.maximum(w, 0.01)
    return np.where((w > 0.72) & (a > 0.6) & (a < 35), image - a, np.nan)


def rotate(im, pa):
    # +x means east on output arrays.
    ok = np.isfinite(im)
    u = mat(pa)
    loc = [R + u[1, 0] * X + u[1, 1] * Y, R + u[0, 0] * X + u[0, 1] * Y]
    w = ndi.map_coordinates(ok.astype("f"), loc, order=1)
    z = ndi.map_coordinates(np.nan_to_num(im), loc, order=3)
    return np.where(w > 0.985, z, np.nan)


def combine(z):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(z, axis=0)
        return np.nanmean(np.where(abs(z - med) < 0.24, z, np.nan), 0)


def smooth(d, s=1):
    w = ndi.gaussian_filter(np.isfinite(d).astype("f"), s)
    return np.where(
        w > 0.75, ndi.gaussian_filter(np.nan_to_num(d), s) / np.maximum(0.1, w), np.nan
    )
