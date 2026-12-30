"""Empirical spectra learned on three plates, tested on the last one."""

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve
from triple import target, matrix


def design(arr, shifts, h):
    # Piecewise linear stellar spectra on independent rest wavelength grids.
    x, y, w = arr.transpose(1, 0, 2)
    ok = w > 0
    i, p = np.where(ok)
    z = (x[i, p, None] - x.min() + 235 - shifts[i]) / h
    n = int(np.ceil((x.max() - x.min() + 470) / h)) + 2
    k = z.astype(int)
    f = z - k
    nc = shifts.shape[1]
    cells = k + np.arange(nc) * n
    j = np.arange(len(i))
    cols = np.column_stack([cells, cells + 1])
    a = coo_matrix(
        (np.c_[1 - f, f].ravel(), (np.repeat(j, 2 * nc), cols.ravel())),
        shape=(len(i), n * nc),
    ).tocsr()
    return i, a, y[i, p], w[i, p]


def test(ka=48, kb=113, h=5.0, prior=18000.0, kc=0.0, band=None, weak=None):
    m, b = target()
    u = matrix()[:, 0, 3]
    vel = [ka * u]
    if kc is not None:
        vel.append(u * kc)
    if kb is not None:
        vel.append(-kb * u)

    def one(arr):
        i, X, y, w = design(arr, np.array(vel).T, h)
        tr = m[i, 2] != 7441
        d = X[tr]
        ridge = np.full(d.shape[1], prior, dtype=float)
        if weak is not None and kb is not None:
            ridge[-len(ridge) // len(vel) :] = weak
        A = d.T @ d.multiply(w[tr, None]) + diags(ridge, format="csc")
        r = spsolve(A, d.T @ (w[tr] * y[tr]))
        cost = w * (y - X @ r) ** 2
        return np.bincount(i, weights=cost, minlength=len(m))

    return np.array([one(b[:, j]) for j in range(3) if band is None or j == band])


def sensitivity():
    results = []
    for h in (5, 7):
        base = test(kb=None, h=h)
        for w in (18000, 1e5, 2.5e5, 5e5, 1e6, 2e6):
            gains = [
                (base - test(kb=k, h=h, weak=w))[:, 17:].sum() for k in (113, -113)
            ]
            results.append(gains)
            print(
                "Training-only empirical spectra, reserve gains",
                h,
                w,
                np.round(gains, 1),
            )
    for k in (-12, -6, -2, 0, 2, 6, 12, 20, 48, None):
        b = test(kc=k, weak=5e5)
        print(
            "C coefficient",
            k,
            "fit and withheld costs",
            round(b[:, :17].sum()),
            round(b[:, 17:].sum()),
        )
    return np.array(results)
