"""Third epoch check in broad F444W. Keep the gap relative, no cross-band fit."""

import numpy as np

from motion import fit_all
from obtain import WCS, headers, part
from register import AXIS, DEG, DX, SKY, XY, cut

NAMES = [
    "jw04866-o001_t001_nircam_clear-f444w_i2d.fits",
    "jw04531-o001_t001_nircam_clear-f444w_i2d.fits",
]


def fetch(fn):
    main, h, k = headers(part((fn, 0, 144000)))
    w = WCS(h, fix=False)
    nx = h["NAXIS1"]
    print(fn, nx, h["NAXIS2"], h["MJD-BEG"], h["MJD-END"], main["CAL_VER"])
    locations = w.all_world2pix(SKY + XY[7:9] / DEG, 0)
    lo, hi = int(locations[:, 1].min()) - 90, int(locations[:, 1].max()) + 91
    start, stop = k + lo * nx * 4, k + hi * nx * 4
    raw = part((fn, start, stop))
    im = np.frombuffer(raw, dtype=">f4").reshape(-1, nx)
    w.wcs.crpix[1] -= lo
    dx = DX["470"]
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
