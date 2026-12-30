"""Register images to a propagated star field. No shell structure used in registration."""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.spatial import cKDTree
from astropy.wcs import WCS
from astropy.io import fits
from obtain import C, ROOT, FAMILIES, gaia

CENTER = np.array([315.5785, 36.69475])
DEG = np.array([np.cos(np.deg2rad(CENTER[1])), 1.0]) * 3600


def world(xy):
    return CENTER + xy / DEG


def refs():
    d = gaia()
    p = (d[["ra", "dec"]].to_numpy() - CENTER) * DEG
    d["x"], d["y"] = p.T
    d["r"] = np.linalg.norm(p, axis=1)
    d["held"] = np.arange(len(d)) % 3 == 0
    return d


def peaks(im, wt):
    ok = np.isfinite(im) & (wt > 0)
    z = im[ok][::13]
    level = np.median(z)
    ims = np.where(ok, im - level, 0.0)
    bl = gaussian_filter(ims, 0.9) - gaussian_filter(ims, 3.5)
    noise = 1.4826 * np.median(abs(bl[ok][::11]))
    y, x = np.where((bl == maximum_filter(bl, 7)) & (bl > 7 * noise))
    pos = []
    for i, j in zip(x, y):
        b = ims[j - 4 : j + 5, i - 4 : i + 5]
        if b.shape != (9, 9) or not ok[j - 3 : j + 4, i - 3 : i + 4].all():
            continue
        yy, xx = np.mgrid[-4:5, -4:5]
        f = b - np.median(b[xx * xx + yy * yy >= 12])
        u = v = 0.0
        for _ in range(6):
            win = np.exp(-0.5 * ((xx - u) ** 2 + (yy - v) ** 2) / 1.4**2)
            s = (win * f).sum()
            if s <= 0:
                break
            u = (win * f * xx).sum() / s
            v = (win * f * yy).sum() / s
        if s > 0 and u * u + v * v < 3 and (b > 0).sum() > 6:
            pos.append([i + u, j + v])
    return np.asarray(pos)


def col(xy):
    return np.c_[np.ones(len(xy)), xy]


def register(name):
    p = next(C.glob(name + "_dr?.fits"))
    with fits.open(p) as h:
        t = h[0].header["EXPSTART"]
        w = WCS(h["SCI"].header)
        im = h["SCI"].data.copy()
        wt = h["WHT"].data.copy()
        flt = h[0].header.get("FILTER2", "")
        if flt.startswith("POL"):
            assert "F606W" in h[0].header["FILTER1"]
    d = refs()
    d = d[(d.r > 24) & (d.r < 95) & (d.phot_g_mean_mag.between(14.0, 20.1))].copy()
    d["t"] = t
    dt = (t - 57388.5) / 365.25
    xy = d[["x", "y"]].to_numpy()
    motion = dt * d[["pmra", "pmdec"]].to_numpy() / 1000
    target = xy + motion
    train = ~d.held.to_numpy()
    # Blind test positions use no proper motions for identification.
    expected = np.where(train[:, None], target, xy)
    det = peaks(im, wt)
    sky = (w.all_pix2world(det, 0) - CENTER) * DEG
    use = np.linalg.norm(sky, axis=1) > 21
    sky = sky[use]
    tree = cKDTree(sky)
    candidates = tree.query_ball_point(expected[train], 3)
    shift = np.vstack(
        [sky[ids] - a for ids, a in zip(candidates, expected[train]) if ids]
    )
    pop = cKDTree(shift).query_ball_point(shift, 0.18, return_length=True)
    near = shift[pop.argmax()]
    offset = np.median(shift[np.linalg.norm(shift - near, axis=1) < 0.18], axis=0)
    dist, j = tree.query(expected + offset)
    found = sky[j]
    sel = train & (dist < 0.35)
    for threshold in [0.18, 0.09, 0.055, 0.04]:
        assert sel.sum() >= 7, (name, sel.sum(), offset)
        reg = np.linalg.lstsq(col(target[sel]), found[sel] - target[sel], rcond=None)[0]
        resid = found - target - col(target) @ reg
        sel = train & (np.linalg.norm(resid, axis=1) < threshold)
    fit = np.linalg.lstsq(col(target[sel]), found[sel] - target[sel], rcond=None)[0]
    detxy = (found - fit[0]) @ np.linalg.inv(np.eye(2) + fit[1:])
    hit = dist < 0.45
    d["id"] = name
    d["keep"] = sel | (~train & hit)
    d["found"] = hit
    d["east"], d["north"] = detxy.T
    d["dx"], d["dy"] = ((detxy - target) * 1000).T
    d["pix_x"], d["pix_y"] = found.T
    r = (d.dx**2 + d.dy**2) ** 0.5
    htest = d.held & d.keep
    print(
        name,
        t,
        "stars",
        len(det),
        sel.sum(),
        htest.sum(),
        "residual mas",
        np.round([r[sel].median(), r[htest].median(), r[htest].max()], 2),
        "shift",
        offset.round(3),
        "affine",
        fit[1:].ravel().round(6),
        flush=True,
    )
    return d, im, wt, w, fit


def grid(name):
    d, im, wt, w, fit = register(name)
    # Interpolate to an east/north grid, avoiding missing data.
    yy, xx = np.mgrid[-630:631, -630:631] * 0.04
    coord = np.c_[xx.ravel(), yy.ravel()]
    loc = coord + col(coord) @ fit
    pp = w.all_world2pix(world(loc), 0)
    ok = np.isfinite(im) & (wt > 0)
    z = map_coordinates(
        np.where(ok, im, 0.0), pp.T[::-1], order=3, mode="constant", cval=np.nan
    )
    keep = map_coordinates(ok.astype("f"), pp.T[::-1], order=1, mode="constant")
    z[keep < 0.999] = np.nan
    np.save(C / (name + ".npy"), z.reshape(xx.shape))
    return d


def prepare(keys):
    ds = [grid(s) for key in keys for s in FAMILIES[key]]
    for g in ds:
        g.to_csv(C / (g.id.iloc[0] + "-stars.csv"), index=False)
    return pd.concat(ds, ignore_index=True)


if __name__ == "__main__":
    import sys

    prepare(sys.argv[1:])
