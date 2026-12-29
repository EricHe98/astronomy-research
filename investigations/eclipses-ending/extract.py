"""Background-subtracted TESS flux and difference-image inputs."""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from obtain import path, POS


def extract(k, s):
    with fits.open(path((k, "S", s))) as h:
        b = h[1].data
        x, y = WCS(h[2].header).world_to_pixel_values(*POS[k])
        xy = np.array([x, y])
        det = xy + [h[1].header["1CRV4P"], h[1].header["2CRV4P"]]
        if not (44 <= det[0] <= 2092 and 0 <= det[1] <= 2048):
            return None
        t = b["TIME"] + h[1].header["BJDREFI"] - 2400000
        ok = (
            (b["QUALITY"] == 0)
            & np.isfinite(t)
            & np.all(np.isfinite(b["FLUX"]), axis=(1, 2))
        )
        t = t[ok]
        f = b["FLUX"][ok].astype(float)
        yy, xx = np.indices(f.shape[1:])
        r = np.hypot(xx - x, yy - y)
        # Fixed pixels from the fainter half of the local background outside 3 pixels.
        ref = np.nanmedian(f, axis=0)
        bg = (r > 3) & (ref <= np.median(ref[r > 3]))
        sky = np.median(f[:, bg], axis=1)
        clean = f - sky[:, None, None]
        mask = np.array([r < 1.5, r < 1.0, r < 2.0])
        a = np.array([clean[:, m].sum(axis=1) for m in mask]).T
        return t, a, xy, clean, sky, det
