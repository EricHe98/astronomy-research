"""Center on the tracked primary, correct the detector geometry and stack by visit."""

import json
import sys
import warnings

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares

from obtain import VISITS, C, roster
from peaks import STEP, N, X, Y


def read(root):
    from astropy.io import fits
    from astropy.wcs import WCS

    with np.load(C / (root + ".npz")) as z:
        h, s = [fits.Header.fromstring(str(z[k])) for k in "hs"]
        x, y = int(z["x"]), int(z["y"])
        a = z["a"].astype(float)
        a[z["q"] != 0] = np.nan
        dig = [str(z[k]) for k in ("sha", "dsha")]
    assert s["BUNIT"] == "ELECTRONS" and h["TARGNAME"] in ["331P", "P2012F5"]
    for k in list(s):
        if k.startswith(("CPDIS", "DP", "D2IM", "DET2IM")):
            del s[k]
    w = WCS(s, naxis=2, fix=False)
    xy = w.all_world2pix([[h["RA_TARG"], h["DEC_TARG"]]], 0)[0] - [x, y]
    item = {
        "root": root,
        "sec": h["EXPTIME"],
        "mjd": (h["EXPSTART"] + h["EXPEND"]) / 2,
        "roll": s["ORIENTAT"],
        "guess": xy.tolist(),
        "crop": [x, y],
        "sha256": dig,
    }
    return a, w, item


def median(a, axis=0):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(a, axis)


def center(frames):
    # Locate the common, tracked source on chips with small ephemeris offsets.
    shifts = []
    for a, _, m in frames:
        x, y = np.rint(m["guess"]).astype(int)
        assert min(x, y, a.shape[1] - x, a.shape[0] - y) > 84
        tile = a[y - 80 : y + 81, x - 80 : x + 81]
        shifts.append((tile - np.nanmedian(tile)) / m["sec"])
    f = median(np.array(shifts))
    sm = gaussian_filter(np.clip(np.nan_to_num(f), -0.05, 0.5), 1.35)
    yy, xx = np.unravel_index(sm.argmax(), sm.shape)
    assert 4 < xx < 156 and 4 < yy < 156
    return np.array([xx, yy]) - 80


def centroid(a, guess):
    x, y = guess
    patch = a[y - 5 : y + 6, x - 5 : x + 6]
    yg, xg = np.mgrid[-5:6, -5:6]
    valid = np.isfinite(patch)
    z = patch[valid]
    sky = np.nanmedian(z)
    peak = np.percentile(z, 98) - sky

    def resid(q):
        dx, dy, w, h, b = q
        pred = h * np.exp(-0.5 * ((xg[valid] - dx) ** 2 + (yg[valid] - dy) ** 2) / w**2)
        return (z - pred - b) / np.sqrt(20 + max(0, sky) + np.maximum(0, pred))

    fit = least_squares(
        resid,
        [0, 0, 1, peak, sky],
        bounds=([-3, -3, 0.4, 0, -np.inf], [3, 3, 2.7, np.inf, np.inf]),
        loss="soft_l1",
        f_scale=3.0,
    )
    assert fit.success
    return guess + fit.x[:2], fit.x[2:4]


def inverse(w, xy):
    # Evaluate inverse TAN + SIP on a grid, then interpolate the distortion
    # as a local cubic including cross terms. Use astrocentric east and north.
    t = np.linspace(-N, N, 13)
    y, x = np.meshgrid(t, t)
    ra, dec = w.all_pix2world([xy], 0)[0]
    world = np.column_stack(
        [
            ra - x.ravel() * STEP / (3600 * np.cos(np.deg2rad(dec))),
            dec + y.ravel() * STEP / 3600,
        ]
    )
    target = w.all_world2pix(world, 0, tolerance=1e-7)
    terms = [(i, n - i) for n in range(4) for i in range(n + 1)]
    design = np.column_stack([x.ravel() ** i * y.ravel() ** j for i, j in terms])
    coeff = np.linalg.lstsq(design, target, rcond=None)[0]
    assert np.max(abs(design @ coeff - target)) < 0.01
    return np.array(
        [sum(c * X**i * Y**j for c, (i, j) in zip(row, terms)) for row in coeff.T]
    )


def resample(a, w, m, shift):
    xy, shape = centroid(a, np.rint(m["guess"]).astype(int) + shift)
    m.update(center=xy.tolist(), shape=shape.tolist())
    loc = (inverse(w, xy + m["crop"]) - np.array(m["crop"])[:, None, None])[::-1]
    b = map_coordinates(np.nan_to_num(a), loc, order=1)
    wt = map_coordinates(np.isfinite(a).astype(float), loc, order=1)
    b[wt < 1 - 1e-6] = np.nan
    sky = np.nanmedian(b)
    m.update(sky=sky)
    return (b - sky) / m["sec"]


def stack(images, min_n=3):
    # Reject cosmic rays and trails before taking a clipped mean. For bright
    # pixels allow variable flux, jitter and subpixel sampling of the core.
    med = median(images)
    noise = np.array([np.nanmedian(abs(a)) * 1.4826 for a in images])
    ok = abs(images - med) < (3.5 * noise[:, None, None] + 0.5 * abs(med))
    count = np.sum(ok, axis=0)
    return np.where(
        count >= min_n, np.where(ok, images, 0).sum(0) / np.maximum(count, 1), np.nan
    )


def group(keys):
    groups = []
    for k in keys:
        a = read(k)
        if not groups or a[-1]["mjd"] - groups[-1][-1][-1]["mjd"] > 0.018:
            groups.append([])
        groups[-1].append(a)
    return groups


def stacked(keys):
    groups = group(keys)
    images = []
    info = []
    labels = []
    for i, g in enumerate(groups):
        shift = center(g)
        for a, w, m in g:
            z = resample(a, w, m, shift)
            print(
                m["root"],
                i,
                m["sec"],
                shift,
                np.round(m["center"], 2),
                np.round(m["shape"], 2),
                flush=True,
            )
            images.append(z)
            m["orbit"] = i
            info.append(m)
            labels.append(i)
    data = np.array(images)
    orbits = np.stack([stack(data[np.array(labels) == i]) for i in range(len(groups))])
    return stack(data), orbits, info


def build(name, prefixes):
    keys = [
        x["observation_id"] for x in roster() if x["observation_id"][:6] in prefixes
    ]
    whole, orbits, info = stacked(keys)
    np.savez_compressed(
        C / (name + "-stack.npz"), full=whole, orbits=orbits, info=json.dumps(info)
    )
    print(name, len(keys), len(orbits), np.isfinite(whole).mean())


if __name__ == "__main__":
    for k in sys.argv[1:]:
        build(k, {"2015": ["icxa01"], "2018": ["idnt54", "idnt55"], **VISITS}[k])
