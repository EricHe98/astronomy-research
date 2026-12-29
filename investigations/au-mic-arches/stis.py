"""Detector registration, sky rotation and reference subtraction for STIS."""

import warnings
from functools import lru_cache

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates as sample
from scipy.ndimage import median_filter

from obtain import C, ids

S = 0.05077
PA = 128.0
r = np.arange(-4, 4.001, 0.025)
z = np.arange(-0.6, 0.6001, 0.025)
U, V = np.meshgrid(r, z)


def basis(a):
    t = np.radians(a - PA)
    return np.array([[np.sin(t), np.cos(t)], [np.cos(t), -np.sin(t)]])


def center(d, deep):
    y = 213 if deep else 67
    x = 309 if deep else 307
    a = np.r_[35:68] if deep else np.r_[25:50]
    a = np.r_[-a, a]
    means = []
    for sign in [-1, 1]:
        p = d[y + sign * a + np.arange(-7, 8)[:, None], x + a].astype(float)
        prof = np.median(p / np.max(p, axis=0), axis=1)
        i = np.argmax(prof[3:12]) + 3
        l, m, b = prof[i - 1 : i + 2]
        means.append(i - 7 + 0.5 * (l - b) / (l + b - 2 * m))
    return np.array([x + (means[0] - means[1]) / 2, y + np.mean(means)])


# The final audit requires all nonzero-weight inputs in both bilinear
# interpolation steps to have DQ=0. Retain the historical masks as benchmarks.
ZERO = "zero-dq"


def raw(i, strict=False):
    with fits.open(C / (i + "_crj.fits")) as h:
        d = h[1].data.astype(float)
        dq = h[3].data
        b = h[1].header
        a = b["ORIENTAT"]
        e = b["EXPTIME"]
        deep = i[-2] == "3"
        ctr = center(d, deep)
        n = 95 if deep else 65
        Y, X = np.mgrid[-n : n + 1, -95:96]
        co = [Y + ctr[1], X + ctr[0]]
        bad = (dq & 16) != 0
        d[bad] = median_filter(d, 3)[bad]
        valid = (
            ((dq == 0) if strict == ZERO else ((dq & ~16) == 0)) & (d < 93000) & (d > 0)
        )
        image = sample(d, co, order=1 if strict else 3) / e
        good = sample(valid.astype(float), co, order=1) > (
            1 - 1e-9 if strict == ZERO else 0.999
        )
        dist = np.hypot(X, Y)
        usable = (
            good
            & (abs(X) > (13 if deep else 9))
            & (abs(abs(Y) - abs(X)) > 5)
            & (Y < 76)
        )
        frame = basis(a)
        cross = frame[1, 0] * X + frame[1, 1] * Y
        sky = abs(cross) > 7
        norm = np.median(image[usable & sky & (dist > 38) & (dist < 58)])
        return image / norm, usable, sky, a, ctr, n


def median(stack):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(stack, axis=0)


REF = ["obiw33", "obiw37", "odlv02", "odlv04", "oe3m03", "oebg03"]


def reduce(years, step, ref=False, strict=False):
    keys = [i for y in years for i in ids(y, step)]
    frames = [raw(i, strict) for i in keys]
    model = median([np.where(m & sky, d, np.nan) for d, m, sky, *_ in frames[:9]])
    if ref:
        stars = [raw(v + f"0{step}0", strict) for v in REF]
        model = median([np.where(m, d, np.nan) for d, m, *_ in stars])
    result = []
    for d, m, sky, a, ctr, n in frames:
        ratio = d / model
        use = m & sky & np.isfinite(ratio)
        # normalize outside the disk to the reference library (which includes the benchmark rolls)
        D = d - np.nanmedian(ratio[use]) * model
        ok = m & np.isfinite(D)
        X, Y = basis(a)
        co = [n + (Y[0] * U + Y[1] * V) / S, 95 + (X[0] * U + X[1] * V) / S]
        pix = sample(np.where(ok, D, 0), co, order=1)
        weight = sample(ok.astype(float), co, order=1)
        result.append(
            np.where(weight > (1 - 1e-9 if strict == ZERO else 0.975), pix, np.nan)
        )
    return np.array(result).reshape(len(years), 3, len(z), len(r))


BAR = {
    2018: ["odlv21", "odlv23", "odlv25"],
    2020: ["oe3m05", "oe3m06", "oe3m07"],
    2022: ["oenf05", "oenf06", "oebg55", "oebg56"],
}
FREF = {2018: ["odlv22", "odlv24"], 2020: ["oenf07"], 2022: ["oenf07"]}


def barnames(v):
    if v == "odlv24":
        return [v + "0" + j + "0" for j in "1235679ab"]
    return [
        v + f"0{j}0"
        for j in range(1, 7 if v.startswith(("oebg", "oenf", "odlv22")) else 10)
    ]


@lru_cache(None)
def bimage(i, strict=False):
    with fits.open(C / (i + "_crj.fits")) as f:
        h = f[1].header
        a = h["ORIENTAT"]
        x, y = 969, 50 if len(f[1].data) == 100 else 118
        d = f[1].data.astype(float) / h["EXPTIME"]
        bad = (f[3].data & 16) != 0
        d[bad] = median_filter(d, 3)[bad]
        q = np.r_[21:39]
        q = np.r_[-q, q]
        vals = []
        for sign in [-1, 1]:
            p = d[y + sign * q + np.arange(-6, 7)[:, None], x + q]
            prof = np.median(p / p.max(0), axis=1)
            j = np.argmax(prof[2:11]) + 2
            l, m, b = prof[j - 1 : j + 2]
            vals.append(j - 6 + 0.5 * (l - b) / (l + b - 2 * m))
        cx = x + (vals[0] - vals[1]) / 2
        cy = y + np.mean(vals)
        Y, X = np.mgrid[-84:85, -48:49]
        co = [cy + Y, cx + X]
        im = sample(d, co, order=1 if strict else 3, cval=0.0)
        ok = (im > 0) & (abs(Y) > (7 + 0.07 * abs(X))) & (abs(abs(X) - abs(Y)) > 5)
        if strict:
            good = (
                ((f[3].data == 0) if strict == ZERO else ((f[3].data & ~16) == 0))
                & (d > 0)
                & (f[1].data < 93000)
            )
            ok &= sample(good.astype(float), co, order=1) > (
                1 - 1e-9 if strict == ZERO else 0.999
            )
        return im, ok, a


def bars(y, strict=False):
    model = []
    for key in FREF[y]:
        for i in barnames(key):
            d, m, _ = bimage(i, strict)
            use = m & (abs(np.arange(-84, 85)[:, None]) < 42)
            model.append(np.where(m, d / np.median(d[use]), np.nan))
    ref = median(model)
    results = []
    for key in BAR[y]:
        frames = []
        for i in barnames(key):
            d, m, a = bimage(i, strict)
            X, Y = basis(a)
            co = [84 + (Y[0] * U + Y[1] * V) / S, 48 + (X[0] * U + X[1] * V) / S]
            y0, x0 = np.mgrid[-84:85, -48:49]
            valid = m & np.isfinite(ref)
            control = (
                valid & (abs(X[1] * x0 + Y[1] * y0) > 10) & (np.hypot(x0, y0) < 47)
            )
            scale = np.median(d[control] / ref[control])
            resid = sample(np.where(valid, d / scale - ref, 0), co, order=1)
            frames.append(
                np.where(
                    sample(valid.astype(float), co, order=1)
                    > (1 - 1e-9 if strict == ZERO else 0.975),
                    resid,
                    np.nan,
                )
            )
        results.append(median(frames))
    return np.array(results)


def strips(years):
    return np.array(
        [
            np.concatenate([reduce(years, s, ref=b) for s in (3, 1)], axis=1)
            for b in [False, True]
        ],
        dtype=np.float32,
    )
