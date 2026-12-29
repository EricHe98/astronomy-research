"""Independent 1995 Planetary Camera registration to continuum stars."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.wcs import WCS

from obtain import part, start
from register import C, tie, warp


def native(i):
    n = f"u2qr010{i}t_c0m"
    h, k, pos = start(n)
    assert (
        k["DETECTOR"] == 1 and k["BITPIX"] == -32 and k["NAXIS1"] == k["NAXIS2"] == 800
    )
    z = (
        np.frombuffer(part(n, pos, 800**2 * 4), dtype=">f4")
        .reshape(800, 800)
        .astype(float)
    )
    return z / h["EXPTIME"], WCS(k)


def pc():
    with ThreadPoolExecutor(3) as th:
        b = list(th.map(native, range(1, 8)))
    a = np.stack([x for x, _ in b])
    med = np.median(a[2:], axis=0)
    keep = np.abs(a[2:] - med) < 5 * np.sqrt(0.001**2 + np.maximum(0, med) / 10500)
    mean = np.sum(np.where(keep, a[2:], 0.0), axis=0) / np.maximum(keep.sum(axis=0), 1)
    cont = np.min(a[:2], axis=0)
    w = b[0][1]
    U = np.load(C / "stars.npy")
    t, _h = tie(U, warp(cont, w), 0.015)
    _, hh = tie(U, warp(med, w), 0.002)
    # Field distortion determined in continuum. Allow a filter-dependent offset.
    j = hh[:, -1] > 0
    from register import basis

    A = basis(hh[:, 1], hh[:, 2])
    t[0] += np.median((hh[:, 3:5] - A @ t)[j], axis=0)
    print("PC transform", t)
    test = hh[:, -2] == 0
    print(
        "PC holdout",
        np.nanpercentile(
            np.linalg.norm((hh[:, 3:5] - A @ t)[test], axis=1) * 50, [25, 50, 75]
        ),
    )
    mean[:65] = mean[:, :65] = np.nan
    np.save(C / "gridPC.npy", warp(mean, w, t))
    np.save(C / "pc-hold.npy", hh[test, 3:5] - A[test] @ t)


if __name__ == "__main__":
    pc()
