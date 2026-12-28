"""Put the Hubble images on a common SMC-star frame. Offset x west, y north."""

import sys

import numpy as np
import pandas as pd
from astropy.wcs import WCS
from scipy import ndimage as nd
from scipy.spatial import cKDTree

from obtain import C, dec, ra, raw

R = 635
N = 2 * R + 1
yy, xx = np.mgrid[-R : R + 1, -R : R + 1]
rr = np.hypot(xx, yy)
scale = 0.05
co = WCS(naxis=2)
co.wcs.ctype = ["RA---TAN", "DEC--TAN"]
co.wcs.crval = [ra, dec]
co.wcs.cdelt = [-scale / 3600, scale / 3600]
co.wcs.crpix = [1, 1]


def basis(x, y):
    return np.stack(np.broadcast_arrays(1.0, x / R, y / R), axis=-1)


def warp(a, w, t=None):
    # Near-linear gnomonic mapping, interpolate its very small residual curvature.
    g = np.linspace(-R, R, 17)
    u, v = np.meshgrid(g, g)
    x, y = w.all_world2pix(*co.all_pix2world(u, v, 0), 0)
    from scipy.interpolate import RectBivariateSpline

    off = 0 if t is None else basis(xx, yy) @ t
    out = []
    for j, q in enumerate([x, y]):
        step = RectBivariateSpline(g, g, q)(xx[0], xx[0])
        if t is not None:
            step += off[:, :, 0] * np.median(np.diff(q, axis=1)) / (R / 8) + off[
                :, :, 1
            ] * np.median(np.diff(q, axis=0)) / (R / 8)
        out.append(step)
    m = nd.map_coordinates(np.nan_to_num(a), out[::-1], order=3)
    valid = nd.map_coordinates(
        nd.minimum_filter(np.isfinite(a).astype("u1"), 3), out[::-1], order=0
    )
    return np.where(valid, m, np.nan).astype("f4")


def peaks(m, limit=0.3):
    y = nd.gaussian_filter(np.nan_to_num(m), 0.72)
    p = (y == nd.maximum_filter(y, 7)) & (y > limit) & (rr < 603)
    v, u = np.where(p)
    pts = np.stack([u - R, v - R], axis=1)
    d = cKDTree(pts).query(pts, k=2)[0][:, 1]
    return pts[(d > 9) & (y[p] < 130)]


def cores(m, p):
    j, k = np.mgrid[-4:5, -4:5].reshape(2, -1)
    z = m[p[:, 1, None] + R + j, p[:, 0, None] + R + k].astype(float)
    z -= np.nan_to_num(np.median(z[:, np.hypot(j, k) > 3.5], axis=1))[:, None]
    dx = dy = 0
    for i in range(10):
        q = np.exp(-((j - dy) ** 2 + (k - dx) ** 2) / 3.5) * z
        f = q.sum(axis=1, keepdims=True)
        dx = (q @ k[:, None]) / np.maximum(f, 1e-10)
        dy = (q @ j[:, None]) / np.maximum(f, 1e-10)
    return p + np.hstack((dx, dy)), f.ravel()


def ref(m):
    p = peaks(m)
    u, f = cores(m, p)
    return u[(f > 1.4) & (f < 500)]


def tie(U, m, lim=0.4):
    # Coarse shift by mode, then associate isolated peaks.
    P = peaks(m, lim)
    V, f = cores(m, P)
    V = V[(f > 2 * lim) & (f < 700)]
    a = cKDTree(U).sparse_distance_matrix(cKDTree(V), 40, output_type="coo_matrix")
    d = V[a.col] - U[a.row]
    h, _x, _y = np.histogram2d(*d.T, bins=np.arange(-40.5, 41))
    pivot = (
        np.array(np.unravel_index(nd.gaussian_filter(h, 0.65).argmax(), h.shape)) - 40
    )
    dr, i = cKDTree(V).query(U + pivot)
    j = np.flatnonzero(dr < 2.3)
    z = U[j]
    dif = V[i[j]] - z
    A = basis(*z.T)
    train = j % 3 != 0
    mask = train.copy()
    t = np.zeros((3, 2))
    for r in [2, 1, 0.55, 0.35, 0.24, 0.21, 0.21]:
        t = np.linalg.lstsq(A[mask], dif[mask], rcond=None)[0]
        err = dif - A @ t
        mask = train & (np.linalg.norm(err, axis=1) < r * (2.5 if lim < 0.09 else 1))
    hold = ~train
    test = np.linalg.norm(err[hold], axis=1)
    loc = np.linalg.norm(z, axis=1) < 410
    print(
        "shift",
        pivot,
        "n",
        mask.sum(),
        hold.sum(),
        "local test",
        sum(hold & loc),
        "t",
        t.round(3).ravel(),
        "test mas",
        np.percentile(test * 50, [16, 50, 84, 95]).round(2),
        "med",
        np.median(err[hold] * 50, axis=0).round(1),
        flush=True,
    )
    return t, np.column_stack([j, z, dif, err, train, mask])


def register(tags):
    alltags = ["03", "13", "cont", "14a", "14b", "25"]
    for tag in [t for t in alltags if t in tags]:
        a, w, h = raw(tag)
        m = warp(a, w)
        if tag == "03":
            U = ref(m)
            np.save(C / "stars.npy", U)
            t = np.zeros((3, 2))
        else:
            U = np.load(C / "stars.npy")
            print(tag, flush=True)
            t, meta = tie(U, m, 0.04 if tag.startswith("14") else 0.18)
            np.save(C / f"reg{tag}.npy", meta)
            m = warp(a, w, t)
        z = m[(rr < 500) & (rr > 420)]
        print(
            tag,
            "coverage",
            np.mean(np.isfinite(m[rr < 410])),
            np.nanpercentile(z, [10, 50, 99]).round(4),
            flush=True,
        )
        np.save(C / f"grid{tag}.npy", m)
        pd.DataFrame(
            [
                {
                    **h,
                    **dict(
                        zip(["u", "v", "ux", "vx", "uy", "vy"], t.ravel(), strict=True)
                    ),
                }
            ]
        ).to_csv(C / f"info{tag}.csv", index=False)


if __name__ == "__main__":
    register(sys.argv[1:])
