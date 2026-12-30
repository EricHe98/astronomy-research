"""Independent efficiency and matched-field PSF controls."""

import io, warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from obtain import CORE, roster, get, section
from measure import local
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree


def pictor():
    return {
        "pic"
        + ang: "mast:HST/product/hst_17783_01_acs_wfc_f606w-pol"
        + ang
        + "v_jff901_drz.fits"
        for ang in ("0", "60", "120")
    }


def wide(uri):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(io.BytesIO(get(uri, 0, 288000))) as f:
            ph = f[0].header
            a = f["SCI"].header
            w = WCS(a)
            start = f["SCI"].fileinfo()["datLoc"]
            m, n = a["NAXIS2"], a["NAXIS1"]
            im = (
                np.frombuffer(get(uri, start, m * n * 4), ">f4")
                .reshape(m, n)
                .astype("f")
            )
            return im, w, ph["PA_V3"]


def stars(z):
    a = gaussian_filter(z, 1) - gaussian_filter(z, 4)
    y, x = np.where(
        (a == maximum_filter(a, 11)) & (a > max(0.007, 6 * np.median(abs(a[z != 0]))))
    )
    b = np.argsort(-a[y, x])[:400]
    return np.c_[x[b], y[b]]


def center(a, pts):
    gridY, gridX = np.mgrid[-5:6, -5:6]
    w = a[pts[:, 1, None, None] + gridY, pts[:, 0, None, None] + gridX].astype(float)
    w -= np.median(w[:, np.hypot(gridX, gridY) >= 4.5], axis=1)[:, None, None]
    w = np.maximum(w, 0) * np.exp(-0.5 * (gridX**2 + gridY**2) / 2.0**2)
    return (
        pts
        + (w[:, None] * np.stack([gridX, gridY])).sum(axis=(-1, -2))
        / np.maximum(1e-9, w.sum(axis=(-1, -2)))[:, None]
    )


def registration(images):
    pts = []
    for a in images:
        p = stars(a)
        k = np.all((p > 8) & (p < np.array(a.shape[::-1]) - 9), axis=1)
        pts.append(center(a, p[k]))
    ans = []
    matched = []
    for q in pts:
        dist, ids = cKDTree(q).query(pts[0])
        z = q[ids] - pts[0]
        shift = np.median(z[dist < 8], axis=0)
        m = np.linalg.norm(z - shift, axis=1) < 1.75
        assert m.sum() >= 5
        ans.append(np.median(z[m], axis=0))
        matched.append(m)
    return np.array(ans), pts[0][np.all(matched, axis=0)]


def field_stamps():
    z = [wide(u) for u in pictor().values()]
    planes = [k[0] for k in z]
    offsets, matches = registration(planes)
    x, y = z[0][1].all_world2pix([[79.85935, -45.76506]], 0)[0]
    i, j = np.rint([x, y]).astype(int)
    k = 85
    return (
        np.array([im[j - k : j + k + 1, i - k : i + k + 1] for im in planes]),
        offsets,
        matches,
        np.mean([b[2] for b in z]),
    )


def field_check(z, offsets, roll):
    from scipy.ndimage import shift
    from polar import polar

    images = np.array(
        [shift(a.astype(float), -off[::-1], order=1) for a, off in zip(z, offsets)]
    )
    k = len(images[0]) // 2
    y, x = np.indices(images.shape[1:])
    iy, ix = np.unravel_index(
        np.where(
            np.hypot(x - k, y - k) < 35,
            gaussian_filter(np.mean(images, axis=0), 1.4),
            0,
        ).argmax(),
        images.shape[1:],
    )
    d = np.hypot(y - iy, x - ix)
    assert min(ix, iy, 2 * k - ix, 2 * k - iy) > 48
    sky = np.median(images[:, (d >= 36) & (d <= 48)], axis=1)
    v = images - sky[:, None, None]
    return (
        np.array([polar(v[:, d < r].sum(axis=1), roll) for r in [16, 24]]),
        np.array([ix, iy]) - k,
    )


def fieldgal(key):
    ro = {**roster(), **roster(True)}
    names = [key + b for b in ("0", "60", "120")]
    z = [wide(ro[n]) for n in names]
    planes = [k[0] for k in z]
    p = []
    for name, (a, w, t) in zip(names, z):
        ip = w.all_world2pix([[CORE.ra.deg, CORE.dec.deg]], 0)[0]
        c = local(*section(ro[name])[:3])[0]
        p.append(np.rint(ip) + c - (len(section(ro[name])[0]) // 2))
    a = planes[0]
    b = gaussian_filter(a, 1.1) - gaussian_filter(a, 4.0)
    iy, ix = np.where((b == maximum_filter(b, 11)) & (b > 0.045))
    pts = np.c_[ix, iy]
    xy = pts - p[0]
    pick = (np.linalg.norm(xy, axis=1) > 50) & (np.linalg.norm(xy, axis=1) < 630)
    pts = pts[pick]
    xy = xy[pick]

    # Only POL0 positions used for detection. Measure all analyzer counts.
    def apert(a, t):
        u = np.rint(xy + t).astype(int)
        y, x = np.mgrid[-10:11, -10:11]
        w = a[u[:, 1, None, None] + y, u[:, 0, None, None] + x].astype(float)
        sky = np.median(w[:, np.hypot(y, x) >= 7.5], axis=1)
        w = w - sky[:, None, None]
        b = gaussian_filter(w, (0, 1, 1))
        ix = np.argmax(
            np.where(np.hypot(x, y) <= 2.5, b, -np.inf).reshape(len(u), -1), axis=1
        )
        pos = center(a, u + np.c_[x.ravel()[ix], y.ravel()[ix]]) - u
        r = np.hypot(x - pos[:, 0, None, None], y - pos[:, 1, None, None])
        return (
            np.array(
                [
                    (w * np.clip(radius + 0.5 - r, 0, 1)).sum(axis=(1, 2))
                    for radius in [2.0, 4.0, 6.0]
                ]
            ),
            w,
        )

    flux, cutouts = zip(*(apert(a, t) for a, t in zip(planes, p)))
    return xy, np.array(flux), z[0][-1], np.array(cutouts)


def control_rows():
    rows = [fieldgal(k) for k in ("16p", "18p", "26p")]
    xy = rows[0][0]
    pairs = [cKDTree(r[0]).query(xy) for r in rows]
    use = np.max([m[0] for m in pairs], axis=0) < 2.0
    out = np.array([np.take(z[1], m[1][use], axis=-1) for z, m in zip(rows, pairs)])
    take = np.argsort(out.mean(axis=1)[:, 1, :].min(axis=0))[-2:][::-1]
    psfs = np.array([z[3][:, m[1][use][take]] for z, m in zip(rows, pairs)])
    return (
        psfs,
        xy[use],
        out,
        np.array([z[2] for z in rows]),
        np.array([len(z[0]) for z in rows]),
    )
