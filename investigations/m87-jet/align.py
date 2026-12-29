"""Tie visits on off-jet compact sources. No use of the jet to determine registration."""

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter
from scipy.spatial import cKDTree

SCALE = 0.025
GRID = np.mgrid[-112:113, -52:521] * SCALE
Y, X = GRID
# Unregistered, unsubtracted samples for the direct 2008 tie. Keep a full
# smoothing margin even for the wider PSF trial, plus off-axis sidebands.
DIRECT = (40, 32, 29, 13, 57, 58, 59, 60)
PATCH = (abs(Y) < 0.75) & (abs(X - 4) < 0.95)


def match(ref, new):
    # Select on reference and reserve a third by sorted position along the field.
    r = ref[(ref[:, 2] > 7) & (ref[:, 3] < 0.09)]
    r = r[np.argsort(r[:, 0])]
    z = new[(new[:, 2] > 4) & (new[:, 3] < 0.094)]
    d, ind = cKDTree(z[:, :2]).query(r[:, :2])
    ok = (d < 0.155) & (cKDTree(r[:, :2]).query(z[ind, :2])[1] == np.arange(len(r)))
    A = np.c_[np.ones(len(r)), r[:, :2]]
    b = z[ind, :2] - r[:, :2]
    test = (np.arange(len(r)) % 3 == 1) & ok
    use = ok & ~test
    for tol in (0.100, 0.065, 0.040, 0.025, 0.020, 0.020):
        assert use.sum() >= 7
        v = np.linalg.lstsq(A[use], b[use], rcond=None)[0]
        res = b - A @ v
        use = ok & ~test & (np.linalg.norm(res, axis=1) < tol)
    return v, A[test, 1:], res[test], use.sum(), res[use]


def tied(data, ref):
    v, hold, res, num, train = match(ref["cat"], data["cat"])
    u, w = v[0, :, None] + (np.eye(2) + v[1:]).T @ np.stack([X.ravel(), Y.ravel()])
    ij = np.array([w / SCALE + 112, u / SCALE + 52])
    im = data["roi"].astype(float)
    out = map_coordinates(np.nan_to_num(im), ij, order=3, cval=np.nan)
    bad = map_coordinates(~np.isfinite(im), ij, order=0, cval=True)
    out[bad] = np.nan
    nuc = np.linalg.solve((np.eye(2) + v[1:]).T, data["nuc"] - v[0])
    return out.reshape(im.shape), nuc, hold, res, num, train


def background(im):
    # Fit galaxy light across the jet. Clip positive compact field sources.
    y = Y[:, 0]
    ok = (abs(y) > 0.88) & (abs(y) < 1.95)
    D = np.c_[np.ones(len(y)), y, y * y]
    z = np.nan_to_num(im)
    side = median_filter(z, size=(7, 5))
    for step in range(3):
        model = D @ np.linalg.lstsq(D[ok], side[ok], rcond=None)[0]
        rms = 1.4826 * np.median(abs(side[ok] - model[ok]), axis=0)
        side = np.where(abs(side - model) > 3 * rms, model, side)
    return im - gaussian_filter(model, (0, 1.3))


def stats(r):
    return np.round(
        1000
        * np.r_[
            np.median(r, axis=0),
            1.4826 * np.median(abs(r - np.median(r, axis=0)), axis=0),
        ],
        1,
    )
