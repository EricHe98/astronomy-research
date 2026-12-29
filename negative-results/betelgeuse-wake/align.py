"""Alignment using other transitions. Mask the seven target lines and Mg II."""

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

from obtain import C, load
from profiles import LIGHT, VAC, VSYS

STEP = 5.0
LAGS = np.arange(-10, 11)
SKIP = np.r_[VAC, 2796.35, 2803.53]


def residuals(w, f, good):
    keep = (w > 2430) & (w < 3040) & good & np.isfinite(f)
    for x in SKIP:
        keep &= abs((w / x - 1) * LIGHT) > (420 if x in SKIP[-2:] else 185)
    # Suppress long wavelength structure within each order before combining.
    t = np.where(keep, f, 0.0)
    sm = lambda x: gaussian_filter1d(x.astype(float), 9.0, axis=-1)
    line = t - sm(t) / np.maximum(0.01, sm(keep))
    key = np.rint(np.log(w[keep] / 2430.0) * LIGHT / STEP).astype(int)

    def mean(x):
        return np.bincount(key, x, minlength=13500)

    hits = mean(np.ones(len(key)))

    def conv(x):
        return gaussian_filter1d(x, 1.4)

    weight = conv(hits)
    result = conv(mean(line[keep])) / np.maximum(0.05, weight)
    a = result[weight > 0.5]
    limit = 5 * np.median(np.abs(a)) if len(a) > 0 else 0.0
    if not limit > 0:
        return np.zeros_like(result)
    return np.where(weight > 0.45, np.clip(result / limit, -1, 1), 0.0)


def continuum(key, n):
    with fits.open(load(n)) as h:
        q = h[1].data
        if n.startswith("o"):
            good = (q["DQ"] & h[1].header["SDQFLAGS"]) == 0
            wave = q["WAVELENGTH"]
            f = q["FLUX"]
        else:
            pix = np.arange(768) + 1 - q["STARTPIX"][:, None]
            wave = q["WAVELENGTH"][:, None] + pix * q["DELTAW"][:, None]
            f = q["ABS_CAL"]
            good = (q["QUALITY"] == 0) & (pix >= 0) & (pix < q["NPOINTS"][:, None])
        return residuals(wave / (1 + VSYS[key] / LIGHT), f, good)


def corr(x, temp):
    out = []
    for sl in [slice(0, 6800), slice(6800, None)]:
        xx = x[:, sl]
        a = np.stack([np.roll(temp[sl], j) for j in LAGS])
        delta = (
            xx
            @ a.T
            / np.maximum(
                1.0e-9, np.linalg.norm(xx, axis=1)[:, None] * np.linalg.norm(a, axis=1)
            )
        )
        out.append(delta)
    return np.stack(out, axis=1)


def maximum(c):
    j = c.argmax(axis=-1)
    k = np.clip(j, 1, len(LAGS) - 2)
    a, b, e = [
        np.take_along_axis(c, (k + q)[..., None], axis=-1)[..., 0] for q in [-1, 0, 1]
    ]
    dx = 0.5 * (e - a) / np.maximum(1.0e-12, 2 * b - a - e)
    return STEP * (LAGS[j] + np.where(k == j, np.clip(dx, -0.5, 0.5), 0))


def offset(c):
    a = c.mean(axis=1)
    split = maximum(c)
    return maximum(a), a.max(axis=1), np.abs(np.diff(split, axis=1)[:, 0])


def run(d):
    f = np.stack([continuum(row.sample, row.id) for row in d.itertuples()])
    ref = np.median(
        f[(d["sample"] == "hst") & (d.offset == 0) & (d.comment == "")], axis=0
    )
    full = corr(f, ref)
    for k in ["tau", "gcru"]:
        ids = d["sample"] == k
        # Own-star reference for relative shifts. Remove each spectrum from its own template.
        for i in d.index[ids]:
            other = f[ids & (d.index != i)]
            t = np.mean(other, axis=0)
            full[i] = corr(f[[i]], t)[0]
    return full.astype("<f4")


if __name__ == "__main__":
    import sys

    from profiles import read

    b = C / "cal" if "--calibrate" in sys.argv else "spectra"
    d, p = read(b)
    cc = run(d)
    with np.load(str(b) + ".npz") as z:
        s = z["spec"]
    np.savez_compressed(str(b) + ".npz", spec=s, cc=cc)
    d["shift"], d["peak"], d["delta"] = offset(cc)
    print(d.groupby("sample")[["shift", "peak", "delta"]].quantile([0.1, 0.5, 0.9]))
