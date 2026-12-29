"""Retrospective GO 12446 F656N illumination check, irrespective of distance."""

import warnings
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
from hubble import C, FLASH
from patches import rot, V, r, phi

RADII = np.arange(3.1, 7.0, 0.2)


def align(k):
    z = np.load(C / f"stamp{k}.npz")
    a = np.nan_to_num(z["im"]).astype(float)
    pa = z["pa"].item()
    # Find the common origin of the four diffraction spikes, excluding charge bleed.
    steps = np.arange(28, 137)
    b = np.deg2rad(pa - 0.55 + np.arange(4) * 90)[:, None]
    path = np.stack([np.sin(b) * steps, np.cos(b) * steps])
    v = gaussian_filter(np.arcsinh(a / np.percentile(a[(r > 2) & (r < 5)], 88)), 1)

    def merit(q):
        d = map_coordinates(v, path + q[:, None, None], order=1)
        return -np.mean(np.minimum(np.mean(d, axis=1), 4))

    mid = z["pos"][::-1]
    init = min(
        [mid + [i, j] for i in range(-15, 16, 3) for j in range(-15, 16, 3)], key=merit
    )
    c = minimize(merit, init, method="Powell").x
    return a, c, pa


def difference(i, j):
    # Fit residual PSF translation and scale in detector coordinates
    pa = V[i][2]
    cur = gaussian_filter(rot(i, pa), 1.0)
    master = gaussian_filter(rot(j, pa), 0.9)
    ref = (r > 2.0) & (r < 8.0)

    def highpass(im):
        return im - gaussian_filter(im, 7)

    c = highpass(cur)
    a = highpass(master)
    ref &= np.abs(np.sin(np.radians(phi - pa - 44.5))) * r > 0.35
    m = ref & (abs(a) > np.percentile(abs(a[ref]), 70))
    coords = np.array(np.where(m))
    t = c[m]

    def loss(u):
        pre = map_coordinates(a, coords + u[:2, None], order=1)
        return np.mean(np.log1p(((t - u[2] * pre) / (np.median(abs(t)) * 0.6)) ** 2))

    v0 = np.median(cur[ref]) / np.median(master[ref])
    fit = minimize(
        loss,
        [0, 0, v0],
        bounds=[(-3, 3), (-3, 3), (0.25 * v0, 2 * v0)],
        method="Powell",
    )
    shift = fit.x
    co = np.indices(cur.shape) + shift[:2, None, None]
    mod = map_coordinates(master, co, order=1) * shift[2]
    print(FLASH[i], FLASH[j], "fit", shift.round(3), "loss", round(fit.fun, 3))
    d = cur - mod
    # Reject the brightest predicted diffraction structure on each annulus and subtract radial median
    ok = np.zeros_like(d, bool)
    nobloom = np.abs(np.sin(np.radians(phi - pa - 44.5))) * r > 0.30
    bins = np.rint(r / 0.1)
    for k in range(15, 90):
        sel = bins == k
        valid = sel & (mod < np.percentile(mod[sel], 85)) & nobloom
        ok |= valid
        d[sel] -= np.median(d[valid])
    return np.where(ok, d, np.nan)


def build():
    V[:] = [align(k) for k in FLASH]
    out = []
    for j in (0, 1):
        group = np.array([difference(i, j) for i in (2, 3, 4, 5, 6)])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            late = np.nanmean(group[3:], axis=0)
        b = group[:3] - late
        # Use the same sector statistic for the target and all rotation controls.
        stats = []
        for rad in RADII:
            m = abs(r - rad) < 0.1
            p = phi[m]
            z = b[:, m]
            stats.append(
                [
                    np.nanmedian(z[:, abs((p - a + 180) % 360 - 180) < 20], axis=1)
                    for a in range(0, 360, 5)
                ]
            )
        out.append(stats)
    return np.asarray(out)
