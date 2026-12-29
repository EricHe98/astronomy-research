"""Fit field stars on native pixels. Common axes east/north in units of 50 mas."""

import json
import sys
import warnings
from functools import lru_cache

import numpy as np
from astropy.io import fits
from astropy.io.fits.verify import VerifyWarning
from scipy.ndimage import (
    gaussian_filter,
    map_coordinates,
    maximum_filter,
    spline_filter,
)

from obtain import DEC, GROUPS, RA, C, library, sip

CS = np.cos(np.deg2rad(DEC))
G = 72000.0


@lru_cache(maxsize=8)
def grid(path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", VerifyWarning)
        # Read the primary array only. Some PSF libraries carry stray trailing padding.
        with path.open("rb") as fp:
            h = fits.Header.fromfile(fp)
            assert h["BITPIX"] == -32
            n = np.prod([h[f"NAXIS{i + 1}"] for i in range(h["NAXIS"])])
            a = np.fromfile(fp, dtype=">f4", count=n)
            assert len(a) == n and np.isfinite(a).all()
        x = np.array([h[f"IPSFX{i:02d}"] for i in range(1, h["NXPSFS"] + 1)])
        y = np.array([h[f"JPSFY{i:02d}"] for i in range(1, h["NYPSFS"] + 1)])
    return a.reshape(-1, len(y), len(x), 101, 101), x, y


def kernels(block, xy, chip):
    a, gx, gy = grid(library(block))
    x, y = xy + 1
    y = np.clip(y, 1, 2048) + 2048 * (2 - chip)

    def interp(x, g):
        j = np.clip(np.searchsorted(g, x), 1, len(g) - 1)
        w = np.clip((x - g[j - 1]) / (g[j] - g[j - 1]), 0, 1)
        return [(j - 1, 1 - w), (j, w)]

    m = sum(w * v * a[:, j, i] for i, w in interp(x, gx) for j, v in interp(y, gy))
    # Common 10-native-pixel normalization in every focus plane.
    yy, xx = np.mgrid[-50:51, -50:51]
    m = m / (m[:, xx * xx + yy * yy <= 40**2].sum(axis=1)[:, None, None] / 16)
    return np.stack([spline_filter(k) for k in m])


def stamp(k, x, y):
    return map_coordinates(k, [50 + 4 * y, 50 + 4 * x], prefilter=False)


class Frame:
    def __init__(self, root):
        with np.load(C / (root + "-box.npz")) as d:
            self.h = fits.Header.fromstring(str(d["header"]))
            self.v = v = json.loads(str(d["info"]))
            self.a = d["sci"].astype(float)
            self.bad = (d["dq"] != 0) | ~np.isfinite(self.a)
        self.w = sip(self.h)
        self.off = np.array([v["x0"], v["y0"]])
        self.base = self.xy(np.zeros((1, 2)))[0]
        self.jac = self.xy(np.eye(2)) - self.base
        self.ps = kernels(v["band"], self.base + self.off, v["chip"])
        self.kernel = self.ps[len(self.ps) // 2]
        self.trans = np.zeros((3, 2))

    def xy(self, p):
        w = p / np.array([G * CS, G]) + [RA, DEC]
        return self.w.all_world2pix(w, 0) - self.off

    def here(self, p):
        return self.xy(p) + self.trans[0] + p @ self.trans[1:]

    def agg(self, p, hw):
        xy = np.rint(p).astype(int)
        y, x = np.mgrid[-hw : hw + 1, -hw : hw + 1]
        x = xy[:, 0, None] + x.ravel()
        y = xy[:, 1, None] + y.ravel()
        ny, nx = self.a.shape
        ok = (x >= 0) & (x < nx) & (y >= 0) & (y < ny)
        i, j = np.clip(x, 0, nx - 1), np.clip(y, 0, ny - 1)
        return x, y, self.a[j, i], ok & ~self.bad[j, i]


def cat():
    # Select from the old green reference, without using year-of-interest flux.
    y, x = np.mgrid[-161:162, -161:162]
    p = np.column_stack((x.ravel(), y.ravel()))
    images = []
    for r in GROUPS["2016-F555W"]:
        f = Frame(r)
        q = f.xy(p)
        z = map_coordinates(
            np.where(f.bad, np.nan, f.a), q.T[::-1], order=1, cval=np.nan
        ).reshape(x.shape)
        images.append(z / f.v["exp"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        a = np.nanmedian(images, axis=0)
    a = np.where(np.isfinite(a), a, np.nanmedian(a))
    b = gaussian_filter(a, 0.65) - gaussian_filter(a, 4)
    keep = (
        (b == maximum_filter(b, 9))
        & (b > 0.013)
        & (x * x + y * y > 16**2)
        & (np.maximum(abs(x), abs(y)) < 155)
    )
    z = np.column_stack((x[keep], y[keep]))[np.argsort(-b[keep])][:450].astype(float)
    return z


def centroids(f, p, k, n=6):
    # Joint sky, flux and two astrometric derivatives, Tukey-like downweighting.
    x, y, d, ok = f.agg(p, 3)
    pos = p.copy()
    sky = np.median(d, axis=1)
    noise = np.sqrt(np.maximum(15.0, sky) + 25.0)
    w = ok * 1.0
    for it in range(n):
        dx = x - pos[:, 0, None]
        dy = y - pos[:, 1, None]
        a = stamp(k, dx, dy)
        ax = (stamp(k, dx - 0.01, dy) - a) * 100
        ay = (stamp(k, dx, dy - 0.01) - a) * 100
        design = np.stack([a, ax, ay, np.ones_like(a)], axis=1)
        t = design * w[:, None, :]
        b = np.linalg.solve(
            t @ design.transpose(0, 2, 1) + np.eye(4) * 1e-10, t @ d[:, :, None]
        )[:, :, 0]
        flux = b[:, 0]
        off = b[:, 1:3] / np.maximum(flux[:, None], 50)
        pos += np.clip(off, -0.65, 0.65)
        model = b[:, 3, None] + a * flux[:, None]
        e = (d - model) / np.sqrt(
            noise[:, None] ** 2
            + np.maximum(0, a * flux[:, None])
            + (0.05 * a * flux[:, None]) ** 2
        )
        w = ok / (1 + (e / max(3, 9 - it * 2)) ** 4)
    good = (
        (ok.sum(axis=1) > 30)
        & (flux / noise > 16)
        & (np.linalg.norm(off, axis=1) < 0.09)
        & (np.linalg.norm(pos - p, axis=1) < 2.7)
        & (np.sum(w * a, axis=1) > 0.42)
    )
    return (
        pos,
        flux,
        good,
        np.sum(ok * np.minimum(e * e, 25), axis=1) / np.maximum(1, ok.sum(axis=1)),
    )


def reg(f, stars):
    pred = f.xy(stars)
    pos, flux, ok, cost = centroids(f, pred, f.kernel)
    # Estimate focus from stars outside the masked supernova neighbourhood.
    good = ok & (cost < 4)
    ids = np.where(good)[0][:45]
    if len(ids) < 6:
        ids = np.where(ok)[0][:30]
    if len(ids) < 5:
        raise ValueError((f.v["f"], len(ids)))
    scores = []
    for k in f.ps:
        _, _, _, chi = centroids(f, pos[ids], k, 3)
        scores.append(np.median(chi))
    j = np.argmin(scores)
    f.kernel = f.ps[j]
    pos, flux, ok, cost = centroids(f, pred, f.kernel)
    X = np.column_stack((np.ones(len(stars)), stars))
    delta = pos - pred
    take = ok & (cost < 7)
    for limit in [1.2, 0.75, 0.5, 0.4]:
        t = np.linalg.lstsq(X[take], delta[take], rcond=None)[0]
        dr = delta - X @ t
        take = ok & (cost < 7) & (np.linalg.norm(dr, axis=1) < limit)
    f.trans = t
    return (
        t,
        int(j),
        int(take.sum()),
        np.std(dr[take], axis=0),
        np.where(take[:, None], dr @ np.linalg.inv(f.jac), np.nan),
        flux,
        ok,
        cost,
    )


def reference():
    p = cat()
    for _ in range(2):
        offsets = np.array([reg(Frame(r), p)[4] for r in GROUPS["2016-F555W"]])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            p += np.nan_to_num(np.nanmedian(offsets, axis=0))
        if not _:
            # Refine first guesses before applying the 0.4-pixel inlier cut.
            delta = []
            for r in GROUPS["2016-F555W"]:
                f = Frame(r)
                pred = f.xy(p)
                pos, _flux, ok, _cost = centroids(f, pred, f.kernel)
                delta.append(
                    np.where(ok[:, None], (pos - pred) @ np.linalg.inv(f.jac), np.nan)
                )
            delta = np.array(delta)
            sel = np.isfinite(delta[:, :, 0]).sum(axis=0) >= 5
            p = p[sel] + np.nanmedian(delta[:, sel], axis=0)
    return p


def run(stages):
    path = C / "stars.npy"
    if not path.exists():
        np.save(path, reference())
    stars = np.load(path)
    print("reference", len(stars))
    for label, roots in GROUPS.items():
        if label.split("-")[0] not in stages and label not in stages:
            continue
        for r in roots:
            out = C / (r + "-xy.npz")
            if out.exists():
                continue
            if r == "j9r78brbq":  # GSC240 pointing. Three inliers, zero residual dof.
                continue
            f = Frame(r)
            t, j, n, rms, dr, flux, ok, cost = reg(f, stars)
            print(r, label, np.round(t[0], 3), j, n, rms.round(3), flush=True)
            assert n >= 6 and np.linalg.norm(t[0]) < 2.5
            np.savez(out, t=t, j=j, n=n, rms=rms, dr=dr, flux=flux, ok=ok, cost=cost)


def aligned(r):
    f = Frame(r)
    with np.load(C / (r + "-xy.npz")) as d:
        f.trans = d["t"]
        f.kernel = f.ps[int(d["j"])]
    return f


if __name__ == "__main__":
    run(sys.argv[1:])
