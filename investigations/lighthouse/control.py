"""Chandra sky alignment and blind jet control."""

from obtain import product, SETS, CACHE
import numpy as np
from scipy.ndimage import gaussian_filter
from astropy.io import fits
from astropy.wcs import WCS


def tangent(obs):
    if obs in SETS["control"]:
        return (275.0914, 7.1853)
    return (165.4375, -61.0277)


def xy(skytable, ra, dec, sel):
    h = skytable.header
    w = WCS(naxis=2)
    first = 1 + skytable.columns.names.index("x")
    for attr, base in [
        ("crval", "TCRVL"),
        ("cdelt", "TCDLT"),
        ("crpix", "TCRPX"),
        ("ctype", "TCTYP"),
    ]:
        setattr(w.wcs, attr, [h[base + str(j)] for j in (first, first + 1)])
    sky = WCS(naxis=2)
    sky.wcs.ctype = w.wcs.ctype
    sky.wcs.crpix = [0, 0]
    sky.wcs.cdelt = [1 / 3600, 1 / 3600]
    sky.wcs.crval = [ra, dec]
    return np.stack(
        sky.all_world2pix(
            *w.all_pix2world(skytable.data["x"][sel], skytable.data["y"][sel], 1), 1
        ),
        -1,
    )


def anchor(pts):
    z = pts[(abs(pts) < 12).all(axis=1)]
    h, ed, _ = np.histogram2d(*z.T, bins=96, range=[[-12, 12]] * 2)
    c = (
        ed[np.array(np.unravel_index(gaussian_filter(h, 1.4).argmax(), h.shape))]
        + 0.125
    )
    for _ in range(10):
        sel = z[np.sum((z - c) ** 2, axis=1) < 1.45**2]
        c = sel.mean(axis=0)
    assert len(sel) > 20
    return c, len(sel), sel.std(axis=0) / np.sqrt(len(sel))


def getjet(obs):
    with fits.open(product(obs, "evt2")) as f:
        a = f["EVENTS"]
        d = a.data
        p = xy(a, *tangent(obs), (d["energy"] > 300) & (d["energy"] < 8000))
        p = p - anchor(p)[0]
        return p[np.sum(p**2, axis=1) < 20**2]


def locate(p):
    h, a, _ = np.histogram2d(*p.T, range=[[-18, 18]] * 2, bins=180)
    m = (a[:-1] + a[1:]) / 2
    x, y = np.meshgrid(m, m, indexing="ij")
    r = np.hypot(x, y)
    bins = (r / 0.5).astype(int).ravel()
    th = np.bincount(bins, h.ravel()) / np.maximum(1, np.bincount(bins))
    bg = th[bins].reshape(h.shape)
    # Search the strongest peak first. Then require the opposite arm of
    # the bipolar ejection to be within 10 degrees of exact opposition.
    z = gaussian_filter(h - bg, 3) / np.sqrt(gaussian_filter(bg, 3) + 0.005)
    valid = (r > 3) & (r < 16)
    axis = np.unravel_index(np.argmax(np.where(valid, z, -np.inf)), z.shape)
    pa = np.arctan2(x, y)
    match = abs(np.sin(pa - pa[axis])) <= np.sin(np.deg2rad(10))
    out = []
    for sign in (1, -1):
        ix = np.unravel_index(
            np.argmax(np.where((sign * y > 0) & valid & match, z, -np.inf)), z.shape
        )
        c = np.array([x[ix], y[ix]])
        within = (x - c[0]) ** 2 + (y - c[1]) ** 2 < 1.35**2
        loc = np.array(
            [
                np.sum((h - bg)[within] * coord[within]) / np.sum((h - bg)[within])
                for coord in (x, y)
            ]
        )
        out.append((*loc, np.linalg.norm(loc), h[within].sum()))
    return np.array(out)


if __name__ == "__main__":
    for oo in [[20207], [20208, 22080]]:
        ans = locate(np.vstack([getjet(o) for o in oo]))
        print(oo, ans)
        if len(oo) == 1:
            assert np.all(abs(ans[:, 2] - [4.27, 8.81]) < 1)
        else:
            assert abs(ans[0, 2] - 6.57) < 1
