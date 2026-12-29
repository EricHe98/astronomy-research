"""Separate Band 6 test in V5668 Sgr. Retain negative sky and sidelobes."""

import numpy as np

from archive import DAY0, C
from hubble import SCALE, growth, weights
from model import RADII, mixture, thin
from scans import K

PRODUCT = "member.uid___A001_X87a_X53c.ari_l.V5668_Sgr_sci.spw19_21_23_25_223798MHz.12m.cont.I.pbcor.fits"
DATE = 58024.07
Y, X = np.mgrid[-140:141, -140:141] * 5.6
R = np.hypot(X, Y)


def cutout():
    import requests
    from astropy.io import fits
    from astropy.wcs import WCS

    from archive import XY

    path = C / PRODUCT
    if not path.exists():
        r = requests.get(
            "https://almascience.eso.org/dataPortal/" + PRODUCT, timeout=(25, 180)
        )
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE") and len(r.content) == 58993920
        path.write_bytes(r.content)
    with fits.open(path) as h:
        a = h[0].header
        assert a["OBJECT"] == "V5668_Sgr" and a["DATE-OBS"].startswith("2017-09-28")
        wc = WCS(a).celestial
        np.testing.assert_allclose(
            wc.pixel_scale_matrix * 3.6e6, np.diag([-5.6, 5.6]), atol=1e-6
        )
        x, y = np.rint(wc.world_to_pixel_values(*XY["sgr"])).astype(int)
        assert (x, y) == (1953, 1893)
        beam = np.array([a["BMAJ"] * 3.6e6, a["BMIN"] * 3.6e6, a["BPA"]])
        return h[0].data.squeeze()[y - 140 : y + 141, x - 140 : x + 141].copy(), beam


def sky(image, beam, angles, lengths, aperture):
    sel = R <= aperture
    b = image[sel].astype(float) - np.median(image[(R > 420) & (R < 730)])
    major, minor, pa = beam
    flux = 1000 * b.sum() * 5.6**2 / (np.pi * major * minor / (4 * np.log(2)))
    b /= b.sum()
    # Second moment is diagnostic only, especially sensitive to negative bowls.
    var = (
        b @ (R[sel] ** 2)
        - (b @ X[sel]) ** 2
        - (b @ Y[sel]) ** 2
        - (major**2 + minor**2) / (8 * np.log(2))
    )
    f = np.linspace(0, 0.011, 401)
    grid = np.arange(-400, 401)
    mat = np.exp(2j * np.pi * grid[:, None] * f)
    out = []
    for angle, length in zip(angles, lengths, strict=True):
        phi = np.deg2rad(angle)
        u = Y[sel] * np.cos(phi) - X[sel] * np.sin(phi)
        # Linear deposition on a 1-mas projected grid.
        j = np.floor(u).astype(int)
        hist = np.bincount(j + 400, b * (1 - (u - j)), minlength=len(grid))
        hist += np.bincount(j + 401, b * (u - j), minlength=len(grid))
        theta = phi - np.deg2rad(pa)
        sigma2 = ((major * np.cos(theta)) ** 2 + (minor * np.sin(theta)) ** 2) / (
            8 * np.log(2)
        )
        h = (hist @ mat) * np.exp(
            -2j * np.pi * f * (u @ b) + 0.5 * (2 * np.pi * f) ** 2 * sigma2
        )
        out.append(np.interp(SCALE[:, None] * K / length, f, h))
    return np.array(out), flux, np.sqrt(var)


def compare_radio(z, d):
    m = d["main"]
    day = d["day"][m]
    w = weights(day)
    age = (day - DAY0["sgr"]) / (DATE - DAY0["sgr"])
    p = d["lsf"][m]
    v = d["v"][m]
    year = day < 58119
    for ap in (270, 320, 370):
        h, flux, r = sky(z["alma"], z["beam"], d["pa"][m], d["len"][m], ap)
        q = mixture(v, p, p[:, None, :] * h)[0]
        g = growth(q, age, w)
        alt = [growth(q[u], age[u], weights(day[u]))[-1] for u in (year, ~year)]
        # Fit a ring to radio-only projections, allowing unresolved emission.
        unscaled = h[:, 75] * p
        qt = mixture(unscaled, p, p[:, None, :] * thin(d["len"][m], RADII))[0]
        ring = RADII[np.argmin(w @ np.sqrt(qt + 0.05**2))]
        j = np.argmin(abs(day - DATE))
        print(
            "ALMA",
            ap,
            "mJy, second-moment rms, fitted ring, nearest scale",
            np.round([flux, r, ring, SCALE[q[j].argmin()]], 4),
        )
        print(
            "radio static scale / fixed loss / static loss / forecast / gain",
            g.round(5),
            "year gains",
            np.round(alt, 5),
        )
        assert g[-1] > 0 and 170 <= ring <= 185
        if ap == 320:
            np.testing.assert_allclose(
                [g[2], g[3], *alt], [0.06858, 0.03204, 0.01325, -0.00003], atol=1e-5
            )
            assert alt[1] < 0
