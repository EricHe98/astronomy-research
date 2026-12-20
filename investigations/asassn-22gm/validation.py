"""Held-out TESS test of the Gaia eclipse clock, fixed location and phase."""

import json

import numpy as np
import pandas as pd
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from cutouts import SECTORS, cut
from optics import optics, response
from scipy.interpolate import CubicSpline
from timing import BASE, CACHE, DAY, DEC, RA, prediction

FORECAST = json.loads((CACHE / "forecast.json").read_text())


def barycentric(a):
    # The FFI times refer to the detector, not this star. Revert the
    # supplied correction and project Earth's position onto the target.
    # Omission of TESS's orbit about Earth costs less than two seconds.
    tc = a["TIME"].astype(float) - a["TIMECORR"].astype(float)
    knots = np.arange(np.floor(np.nanmin(tc)) - 1, np.ceil(np.nanmax(tc)) + 2)
    pos = get_body_barycentric("earth", Time(2457000, knots, format="jd", scale="tdb"))
    unit = SkyCoord(RA, DEC, unit="deg").cartesian.xyz.value
    corr = CubicSpline(knots, unit @ (pos.xyz / c).to_value("s"))(tc)
    return (tc - (BASE - 2457000)) * DAY + corr


def reduce_pixels(s):
    x, y, w, grid = optics(s)
    iy, ix = np.indices((15, 15))
    off = np.hypot(ix - x, iy - y) > 3.6
    with fits.open(cut(s)) as h:
        a = h[1].data
        t = barycentric(a)
        im = np.array(a["FLUX"], dtype=float)
        se = np.array(a["FLUX_ERR"], dtype=float)
        exp = round(h[1].header["TIMEDEL"] * DAY)
        ok = (a["QUALITY"] == 0) & np.isfinite(t)
        ok &= np.isfinite(im + se).all(axis=(1, 2))
    im, se, t = im[ok], se[ok], t[ok]
    near = ~off
    y0, x0 = np.nonzero(near)
    # Regress a common sky level and low-order spatial gradients out
    # using only the outer pixels, through a masked plane.
    basis = np.stack([np.ones_like(ix), ix - x, iy - y], axis=-1)
    levels = np.median(im, axis=0)
    outside = off & (levels <= np.percentile(levels[off], 60))
    base = im[:, outside]
    # Suppress cosmic rays without choosing times based on central flux.
    loc = np.median(base, axis=1, keepdims=True)
    scatter = np.maximum(1.0e-3, 1.4826 * np.median(abs(base - loc), axis=1, keepdims=True))
    bg = np.clip(base, loc - 3 * scatter, loc + 3 * scatter) @ np.linalg.pinv(basis[outside]).T
    stamp = im[:, near] - bg @ basis[near].T
    outer = im[:, off] - bg @ basis[off].T
    prf = response(grid, x, y)[near]
    # Estimate per-pixel errors from first differences and quoted noise.
    scale = np.maximum(
        np.median(se[:, near], 0), 1.4826 * np.median(abs(np.diff(stamp, axis=0)), 0) / np.sqrt(2)
    ).clip(0.001)
    design = np.c_[prf, basis[near]]
    project = np.linalg.pinv(design / scale[:, None])[0] / scale
    # Use the same projection on the template as on the data.
    pred = prediction(t, exp, FORECAST)
    blocks = np.floor((t - t.min()) / DAY).astype(int)
    data, models, tt, dd, apparent, se_out, bases = [], [], [], [], [], [], []
    for i in np.unique(blocks):
        sl = blocks == i
        if sl.sum() < max(24, int(0.45 * DAY / exp)):
            continue
        b = outer[sl]
        d = stamp[sl]
        b = b - np.median(b, axis=0)
        scale_out = np.maximum(1.0e-3, 1.4826 * np.median(abs(b), axis=0))
        z = np.clip(b / scale_out, -6, 6)
        # PCA inputs exclude the source core. Quality clipping is
        # independent of the ephemeris and not based on any one pixel.
        valid = np.median(abs(z), axis=1) < 3.5
        if valid.sum() < max(24, int(0.4 * DAY / exp)):
            continue
        tau = (t[sl][valid] - np.mean(t[sl])) / DAY
        pc = np.linalg.svd(z[valid], full_matrices=False)[0][:, :4]
        X = np.c_[np.ones(len(tau)), tau, tau * tau, pc]
        q = np.linalg.qr(X, mode="reduced")[0]

        def remove(v):
            return v - q @ (q.T @ v)

        a = remove(d[valid])
        # Independently clip isolated pixel defects at eight robust scales.
        mad = np.maximum(scale, 1.4826 * np.median(abs(a), axis=0))
        a = remove(np.clip(a, -8 * mad, 8 * mad))
        model = remove(pred[sl][valid])
        loss = -a @ project
        err = max(1.4826 * np.median(abs(loss - np.median(loss))), np.linalg.norm(scale * project))
        data.append(-a)
        models.append(model)
        bases.append(q)
        tt.append(t[sl][valid])
        dd.extend([i] * len(tau))
        apparent.append(loss)
        se_out.extend([err] * len(tau))
    save = dict(
        t=np.concatenate(tt),
        y=np.concatenate(apparent),
        e=np.array(se_out),
        X=np.concatenate(models),
        day=np.array(dd),
        img=np.concatenate(data),
        target=prf,
        proj=project,
        px=x0,
        py=y0,
        exp=exp,
        basis=np.concatenate(bases),
    )
    np.savez_compressed(CACHE / f"series{s}.npz", **save)
    return save


def statistics(a, key="day"):
    x, y, err = a["X"], a["y"], a["e"]
    group = np.unique(a[key], return_inverse=True)[1]
    den = np.bincount(group, x * x / err**2)
    num = np.bincount(group, x * y / err**2)
    amp = num.sum() / den.sum()
    part = (num.sum() - num) / (den.sum() - den)
    jk = np.sqrt(len(num) - 1) * np.std(part)
    white = 1 / np.sqrt(den.sum())
    se = max(jk, white)
    return dict(
        n=len(x),
        groups=len(num),
        amplitude=amp,
        white=white,
        block=jk,
        err=se,
        z=amp / se,
        minimum=part.min(),
        maximum=part.max(),
    )


def joined(series):
    out = {k: np.concatenate([a[k] for a in series.values()]) for k in ("t", "e", "X", "y")}
    out["day"] = np.floor(out["t"] / DAY)
    out["sector"] = np.concatenate([np.repeat(s, len(a["t"])) for s, a in series.items()])
    return out


if __name__ == "__main__":
    v = {}
    for s in SECTORS:
        a = reduce_pixels(s)
        v[s] = a
        print(s, pd.Series(statistics(a)).round(3).to_dict(), flush=True)
    group = joined({s: a for s, a in v.items() if a["exp"] == 200})
    for k in ("day", "sector"):
        print(k, pd.Series(statistics(group, k)).round(4).to_dict())
