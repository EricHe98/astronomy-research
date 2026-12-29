"""Retrospective F150W flux-scale check using individual integrations on NRCB1."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np

from arc import flux
from obtain import read, select
from reduce import STARS, localize, sample, scene

VISITS = ["01726001001_07101", "07575001001_03101", "07575003001_03101"]


def single(n, ref):
    from scipy.ndimage import median_filter

    w, im, xy, off = read(n)
    p = w.all_pix2world(xy + [0, off] + np.array([[0, 0], [1, 0], [0, 1]]), 0)
    m = ((p[1:] - p[0]) * [-np.cos(np.deg2rad(p[0, 1])), 1]).T * 3600
    good = np.isfinite(im)
    im = np.nan_to_num(im)
    im[~good] = median_filter(im, 3)[~good]
    cent = localize(im, m, xy, STARS)
    dif = cent - ref
    delta = np.nanmedian(dif, axis=0)
    ok = np.linalg.norm(dif - delta, axis=1) < 0.05
    assert ok.sum() >= 3, (n, dif)
    delta = np.median(dif[ok], axis=0)
    # Same common center, same sky, no PSF homogenization for the native comparison.
    s = sample(im, m, xy, delta + [0.07, -0.015], 76)
    sky = np.hypot(*np.mgrid[-18:19, -18:19])

    def starflux(c):
        if not np.isfinite(c).all():
            return np.nan
        z = sample(im, m, xy, c, 18)
        return (
            np.sum(z[sky < 12] - np.median(z[sky >= 14]))
            * 0.02**2
            * (1e6 / 206265) ** 2
        )

    f = flux({"scene": s}, None, psf=False) * 0.02**2 * (1e6 / 206265) ** 2
    return np.r_[ok.sum(), delta, f, [starflux(c) for c in cent]]


def extract():
    ref = scene(select("cal")[-1])
    files = [
        f"jw{visit}_{j:05d}_nrcb1_cal.fits" for visit in VISITS for j in range(1, 10)
    ]
    files += [q["name"] for q in select("test") if q["filter"] == "150"]
    with ThreadPoolExecutor(4) as p:
        t = np.stack(list(p.map(lambda n: single(n, ref), files)))
    print(t[:, [0, 1, 2, 9, 11, 19]].round(2))
    np.savetxt(
        "native.csv",
        t,
        delimiter=",",
        fmt="%.8g",
        header="anchors,west,north,"
        + ",".join(
            ["sector" + str(j) for j in range(8)] + ["ref" + str(j) for j in range(10)]
        ),
    )


if __name__ == "__main__":
    extract()
