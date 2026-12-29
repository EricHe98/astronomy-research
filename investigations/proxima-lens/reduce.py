"""Fit UVIS library point sources. Distort through the full FLC WCS and tie with separate stars."""

import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy.wcs import WCS
from astropy.io import fits
from scipy.ndimage import map_coordinates, spline_filter, gaussian_filter
from scipy.spatial import cKDTree
from functools import lru_cache
from obtain import RA, DEC, C, tap, FIELD

LENS = "5853498713190525696"
S1, S2 = "5853498713199899264", "5853498713190524032"
COS = np.cos(np.deg2rad(DEC))


def pfactor(t):
    x, y, z = get_body_barycentric("earth", t).xyz.to_value("au")
    r, d = np.deg2rad([RA, DEC])
    return np.array(
        [
            x * np.sin(r) - y * np.cos(r),
            (x * np.cos(r) + y * np.sin(r)) * np.sin(d) - z * np.cos(d),
        ]
    )


def plane(sky):
    # Gnomonic about the field center, east and north in mas
    a, d = np.radians(np.asarray(sky)).T
    r, b = np.deg2rad([RA, DEC])
    q = np.sin(b) * np.sin(d) + np.cos(b) * np.cos(d) * np.cos(a - r)
    return (
        np.rad2deg(
            np.array(
                [
                    np.cos(d) * np.sin(a - r),
                    np.cos(b) * np.sin(d) - np.sin(b) * np.cos(d) * np.cos(a - r),
                ]
            ).T
            / q[:, None]
        )
        * 3600000
    )


def field(t):
    d = tap(FIELD)
    d = d[d.pmra.notna()].copy()
    xy = plane(d[["ra", "dec"]])
    r = np.radians(d.ra.values - RA) * np.sin(np.deg2rad(DEC))
    pm = d[["pmra", "pmdec"]].values
    pm = pm + np.column_stack((-r * pm[:, 1], r * pm[:, 0]))
    xy += pm * (t.jyear - 2017.5) + d.parallax.values[:, None] * pfactor(t)
    # Nearby approaching lens, -22 km/s. Perspective acceleration matters at the mas scale.
    l = d.source_id == LENS
    xy[l] += pm[l] * (t.jyear - 2017.5) ** 2 * (22 * 1.0227e-6 * 0.768)
    d[["E", "N"]] = xy
    d["sep"] = np.linalg.norm(xy - xy[l], axis=1)
    d["neighbor"] = cKDTree(xy).query(xy, 2)[0][:, 1]
    return d


@lru_cache
def psfs():
    f = C / "PSFSTD_WFC3UV_F555W.fits"
    h = fits.getheader(f)
    arr = np.array([spline_filter(a) for a in fits.getdata(f)])
    return (
        arr,
        np.array([h[f"IPSFX{i:02}"] for i in range(1, 8)]),
        np.array([h[f"JPSFY{i:02}"] for i in range(1, 9)]),
    )


def weights(pos):
    _, xs, ys = psfs()
    x, y = pos.T
    ix = np.searchsorted(xs, x).clip(1, 6)
    iy = np.searchsorted(ys, y).clip(1, 3)
    dx = (x - xs[ix - 1]) / (xs[ix] - xs[ix - 1])
    dy = (y - ys[iy - 1]) / (ys[iy] - ys[iy - 1])
    idx = ix - 1 + 7 * (iy - 1)
    return np.array([idx, idx + 1, idx + 7, idx + 8]), np.array(
        [(1 - dx) * (1 - dy), dx * (1 - dy), (1 - dx) * dy, dx * dy]
    )


def sample(nodes, x, y, pert=None):
    lib = psfs()[0]
    idx, w = nodes
    val = np.zeros_like(x, dtype=float)
    for k in np.unique(idx):
        i, j = np.nonzero(idx == k)
        val[j] += w[i, j, None] * map_coordinates(
            lib[k], [50 + 4 * y[j], 50 + 4 * x[j]], order=3, prefilter=False
        )
    if pert is not None:
        val += map_coordinates(
            pert, [20 + 4 * y, 20 + 4 * x], order=3, prefilter=False, mode="nearest"
        )
    return val


def fit(
    data, err, good, centers, start, ltv, slope=True, niter=7, pert=None, learn=None
):
    # Subpixel profile and local plane fit, downweight isolated detector hits.
    n = len(data)
    nodes = weights(centers + 1 - ltv)
    y, x = np.indices(data.shape[-2:]).reshape(2, -1) - data.shape[-1] // 2
    d, e, g = [v.reshape(n, -1) for v in (data, err, good)]
    f = np.maximum(
        50,
        np.sum(
            np.where((x * x + y * y <= 5) & g, d - np.median(d, axis=1)[:, None], 0),
            axis=1,
        ),
    )[:, None]
    pos = start - centers
    for phase in range(niter + 1):
        tx = x - pos[:, 0, None]
        ty = y - pos[:, 1, None]
        u = sample(nodes, tx, ty, pert)
        du = (
            sample(nodes, tx - 0.012, ty, pert) - sample(nodes, tx + 0.012, ty, pert)
        ) / 0.024
        dv = (
            sample(nodes, tx, ty - 0.012, pert) - sample(nodes, tx, ty + 0.012, pert)
        ) / 0.024
        X = np.stack(
            [u, du, dv, np.ones_like(u)] + ([tx, ty] if slope else []), axis=-1
        )
        v = np.maximum(e**2, 16) + (0.03 * f * u) ** 2
        ww = g / v
        if phase > 1:
            ww = ww / (1 + (np.abs(res) / (4 * np.sqrt(v))) ** 4)
        A = X.swapaxes(1, 2) * ww[:, None, :]
        cov = np.linalg.pinv(A @ X, hermitian=True)
        b = (cov @ A @ d[:, :, None])[:, :, 0]
        f = np.maximum(50, b[:, :1])
        res = d - (X @ b[:, :, None])[:, :, 0]
        pos += np.clip(b[:, 1:3] / f, -0.35, 0.35)
        pos = np.clip(pos, -2, 2)
    core = tx**2 + ty**2 < 4
    q = np.sum(abs(res) * core * g, axis=1) / f[:, 0]
    sig = np.sqrt(np.maximum(0, cov[:, 1, 1] + cov[:, 2, 2]) / 2) / f[:, 0]
    if learn is not None:
        # Estimate a focus perturbation in the frame, excluding both target stars.
        use = (
            learn
            & (q < 0.19)
            & (f[:, 0] > 6000)
            & (f[:, 0] < 220000)
            & (np.sum(core & ~g, axis=1) == 0)
        )
        if use.sum() >= 15:
            grid = [np.arange(42) - 0.5] * 2
            weight = np.minimum(f[use] / 25000, 1.0) * g[use]

            def deposit(val):
                a = np.histogram2d(
                    (20 + 4 * ty[use]).ravel(),
                    (20 + 4 * tx[use]).ravel(),
                    bins=grid,
                    weights=(val * weight).ravel(),
                )[0]
                return gaussian_filter(a, 0.85)

            delta = deposit(np.clip(res[use] / f[use], -0.015, 0.015)) / np.maximum(
                deposit(1.0), 1.5
            )
            update = spline_filter(delta)
            return fit(data, err, good, centers, centers + pos, ltv, slope, 4, update)
    return centers + pos, b[:, 0], q, sig, np.sum(core & ~g, axis=1)


@lru_cache
def distortion():
    with fits.open(C / "STDGDC_WFC3UV_F555W.fits", memmap=False) as hd:
        return tuple(hd[i].data[:2048, :2052].copy() for i in (1, 2))


def undistort(pos, ltv):
    return np.column_stack(
        [map_coordinates(table, (pos - ltv).T[::-1], order=1) for table in distortion()]
    )


def extract(file, slope=True, emp=True, stationary=False):
    with fits.open(file) as hd:
        h = hd[0].header
        assert h["FILTER"] == "F555W" and hd[1].header["CCDCHIP"] == 2
        ts = (h["EXPSTART"] + h["EXPEND"]) / 2
        t = Time(ts, format="mjd")
        d = field(t)
        w = WCS(hd[1].header, hd)
        xy = d[["E", "N"]].to_numpy(copy=True)
        if stationary:
            # Find both faint stars using only a fixed catalog position. Rebuild the
            # stamps and PSF from scratch but withhold motion and parallax from the search.
            take = d.source_id.isin([S1, S2])
            xy[take] = plane(d.loc[take, ["ra", "dec"]])
        start = w.all_world2pix(xy / [COS * 3.6e6, 3.6e6] + [RA, DEC], 0, quiet=True)
        ny, nx = hd[1].data.shape
        sel = np.all((start > 32) & (start < [nx - 32, ny - 32]), axis=1)
        start = start[sel]
        d = d[sel].copy()
        # Match small telescope pointing errors globally, never tune against the two targets.
        im = hd[1].data
        sm = gaussian_filter(np.clip(im, 0, 40000), 0.72)
        y, x = np.indices((51, 51)).reshape(2, -1) - 25
        i, j = np.rint(start).astype(int).T
        maxima = sm[j[:, None] + y, i[:, None] + x].argmax(axis=1)
        anchors = d.sep.values > 5000
        offsets = np.c_[x[maxima], y[maxima]][anchors]
        center = np.bincount(maxima[anchors]).argmax()
        shift = np.median(
            offsets[np.linalg.norm(offsets - [x[center], y[center]], axis=1) < 3],
            axis=0,
        )
        start += shift
        i, j = np.rint(start).astype(int).T
        y, x = np.indices((9, 9)) - 4
        ii = i[:, None, None] + x
        jj = j[:, None, None] + y
        dat, err, dq = [ext.data[jj, ii] for ext in hd[1:4]]
        good = (
            np.isfinite(dat + err)
            & (err > 0)
            & ((dq.astype(int) & ~(16 | 64 | 4096)) == 0)
        )
        ltv = np.array([hd[1].header["LTV1"], hd[1].header["LTV2"]])
        pos, flux, q, sig, bad = fit(
            np.nan_to_num(dat).astype(float),
            np.nan_to_num(err),
            good,
            np.c_[i, j],
            start,
            ltv,
            slope,
            learn=(anchors & ~d.source_id.isin([S1, S2, LENS]).values) if emp else None,
        )
        sky = plane(w.all_pix2world(pos, 0))
        d[["x", "y"]] = pos
        d[["gx", "gy"]] = undistort(pos, ltv)
        d["dist"] = np.linalg.norm(pos - start, axis=1)
        d[["me", "mn"]] = sky
        d["flux"] = flux
        d["q"] = q
        d["sig"] = sig
        d["bad"] = bad
        d["frame"] = h["ROOTNAME"]
        d["mjd"] = ts
        d["roll"] = h["PA_V3"]
        d["exptime"] = h["EXPTIME"]
        d["pe"], d["pn"] = pfactor(t)
        return d


def batch(slope=True, protect=True, emp=True, refresh=False, stationary=False):
    out = C / (
        "stationary"
        if stationary
        else "epsf" if emp else ("plane" if slope else "flat")
    )
    out.mkdir(exist_ok=True)
    for f in sorted(C.glob("*_flc.fits")):
        root = f.name[:9]
        if protect and root[:6] in ("icpc04", "icdc02"):
            continue
        p = out / (root + ".csv")
        if (p.exists() and not refresh) or fits.getval(f, "EXPTIME") < 30:
            continue
        d = extract(f, slope, emp, stationary)
        print(
            root, len(d), round(d.dist.median(), 2), round(d.q.median(), 3), flush=True
        )
        d.to_csv(p, index=False)
