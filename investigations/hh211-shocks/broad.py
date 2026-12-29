"""Third epoch check in broad F444W. Keep the gap relative, no cross-band fit."""

import numpy as np

from motion import fit_all
from obtain import VISITS, WCS, headers, part
from register import AXIS, DEG, DX, SKY, XY, cut

NAMES = [
    "jw04866-o001_t001_nircam_clear-f444w_i2d.fits",
    "jw04531-o001_t001_nircam_clear-f444w_i2d.fits",
]


def fetch(fn, b="470"):
    main, h, k = headers(part((fn, 0, 144000)))
    w = WCS(h, fix=False)
    nx = h["NAXIS1"]
    print(fn, nx, h["NAXIS2"], h["MJD-BEG"], h["MJD-END"], main["CAL_VER"])
    locations = w.all_world2pix(SKY + XY[7:9] / DEG, 0)
    r = 155 if b == "212" else 90
    lo, hi = int(locations[:, 1].min()) - r, int(locations[:, 1].max()) + r + 1
    assert 0 <= lo < hi <= h["NAXIS2"]
    start, stop = k + lo * nx * 4, k + hi * nx * 4
    raw = part((fn, start, stop))
    im = np.frombuffer(raw, dtype=">f4").reshape(-1, nx)
    w.wcs.crpix[1] -= lo
    dx = DX[b]
    n = int(np.ceil(2.5 / dx))
    return np.stack([cut(im, w, p, np.arange(-n, n + 1), dx) for p in XY[7:9]]), [
        h["MJD-BEG"],
        h["MJD-END"],
    ]


def extract():
    x, y = map(fetch, NAMES)
    return np.stack([x[0], y[0]], axis=1), np.stack([x[1], y[1]])


def inspect(stamps):
    t = np.array([fit_all(z, "470", 7) for z in stamps])
    proj = t[:, :, :2] @ AXIS
    closure = proj[0] - proj[1]
    subset = np.sqrt(np.sum(np.mean((proj[:, 7:] - proj[:, 0, None]) ** 2, axis=1)))
    variant = np.sqrt(np.mean((closure[1:7] - closure[0]) ** 2))
    return t, closure, max(0.03107, subset, variant)


def neighbors(b):
    """Same visits, different line mixtures. Use raw mosaic WCS for both bows."""
    name = {"212": "clear-f210m", "470": "f444w-f466n"}[b]
    data = [fetch(f"jw{visit}_nircam_{name}_i2d.fits", b) for visit in VISITS]
    return np.stack([d[0] for d in data], axis=1), np.array([d[1] for d in data])
