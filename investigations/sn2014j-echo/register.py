"""Internal registration using the galaxy outside the echo search."""

import json
import sys
import warnings

import numpy as np
from scipy.ndimage import gaussian_filter as gf
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve

from extract import STEP, N, prepare, xx, yy
from obtain import CAL, GROUPS, C


def smooth(a, s, threshold=0.25):
    ok = np.isfinite(a)
    w = gf(ok.astype(float), s)
    out = gf(np.where(ok, a, 0), s) / np.maximum(w, 1.0e-9)
    return np.where(w > threshold, out, np.nan)


def hp(a):
    a = np.clip(a, -10, 300)
    v = smooth(a, 1.25, 0.53) - smooth(a, 6)
    return np.nan_to_num(np.clip(v, -18, 18))


def median(a):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmedian(a, axis=0)


def register(a, ref):
    u = hp(a)
    t = ref
    # Omit the entire search region from both registration and refinement.
    corr = fftconvolve(u, t[::-1, ::-1], mode="same")
    peak = np.unravel_index(np.argmax(corr), corr.shape)
    shift = np.array(peak) - N
    quality = corr[peak] / np.sqrt(np.sum(u * u) * np.sum(t * t))
    assert quality > 0.32 and max(abs(shift)) < 50, (shift, quality)
    sel = (xx * xx + yy * yy > 3.65**2) & (xx * xx + yy * yy < 8.8**2)
    yi, xi = np.array(sel.nonzero())[:, ::3]
    b = np.array([yi, xi])
    x = np.stack([np.ones(len(yi)), yy[yi, xi] / 8, xx[yi, xi] / 8])
    vals = t[yi, xi]
    par = np.zeros((2, 3))
    par[:, 0] = shift
    du, dv = np.gradient(u)

    def sample(img):
        return map_coordinates(img, b + par @ x, order=1)

    for j in range(8):
        y = sample(u)
        dy = sample(du)
        dx = sample(dv)
        r = vals - y
        w = (1 + (r / (6 if j < 2 else 3)) ** 2) ** -0.5
        J = np.vstack([x * dy, x * dx, y])
        delta = np.linalg.lstsq(J.T * w[:, None], r * w, rcond=None)[0]
        par += delta[:6].reshape(2, 3)
    # Measure remaining quadrant shifts with one common linearization.
    m = []
    for i in [-1, 1]:
        for j in [-1, 1]:
            k = (i * x[1] > 0) & (j * x[2] > 0)
            m.append(
                np.linalg.lstsq(
                    J[[0, 3, 6]][:, k].T * w[k, None], r[k] * w[k], rcond=None
                )[0][:2]
            )
    return par, quality, np.std(m, axis=0)


def shift(a, par):
    # Interpolate only the valid footprint. Null pixels in the stack stay masked.
    xy = (
        np.array([yy, xx]) / STEP
        + N
        + np.einsum("ij,jkl->ikl", par, [np.ones_like(yy), yy / 8, xx / 8])
    )
    ok = np.isfinite(a)
    wt = map_coordinates(ok.astype(float), xy, order=1)
    approx = smooth(np.clip(a, -50, 500), 1, 0.05)
    # Fill small holes before the spline. Exclude pixels that depended strongly on the fill.
    filled = np.where(ok, a, np.nan_to_num(approx))
    val = map_coordinates(filled, xy, order=3)
    return np.where(wt > 0.65, val, np.nan)


def reference():
    base = median([prepare(r)[0] for r in GROUPS["before"]])
    return np.where(xx * xx + yy * yy > 3.65**2, hp(base), 0.0)


def stack(a, ts):
    """Reject sparse cosmic rays and coadd with exposure weights."""
    core = median(a)
    # Expected rate error from counts and ~4 electrons of read/background noise.
    t = ts[:, None, None]
    sigma = np.sqrt(
        (np.maximum(core, 0) * 115 * t + 16 * 115**2) / t**2 + (0.065 * core) ** 2
    )
    rr = a - core
    w = np.where(np.isfinite(a) & (abs(rr) < 5 * sigma), t, 0)
    total = w.sum(0)
    return np.where(total > 0, np.nansum(a * w, 0) / np.maximum(total, 1), np.nan)


def run(key, ref):
    rows = []
    images = []
    for root in GROUPS[key]:
        a, info = prepare(root)
        par, q, drift = register(a, ref)
        rows.append(
            dict(
                info,
                key=key,
                correlation=q,
                transform=par.tolist(),
                std_pix=drift.tolist(),
            )
        )
        images.append(shift(a, par))
    ts = np.array([r["duration"] for r in rows])
    images = np.array(images)
    a = stack(images, ts)
    print(
        key,
        len(images),
        ts.sum(),
        np.nanmedian(a).round(1),
        np.std([r["std_pix"] for r in rows]),
        par[:, 0].round(2),
        flush=True,
    )
    np.savez_compressed(
        C / f"registered-{key}.npz",
        image=a.astype("f4"),
        parts=images.astype("f4"),
        log=json.dumps(rows, allow_nan=False),
    )


if __name__ == "__main__":
    ref = reference()
    for key in CAL if sys.argv[1:] == ["training"] else sys.argv[1:]:
        run(key, ref)
