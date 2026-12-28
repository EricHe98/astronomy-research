"""Hubble STIS calibration and roll subtraction, in detector coordinates."""

import warnings

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, map_coordinates

from obtain import SETS, C, ids

PIX = 50.77
CS = np.array([-9588.0, 8415.0])
CS1 = np.array([-8915.0, 10020.0])


def spike(a, c, r0=165, r1=280):
    # At these radii both wings of both diagonals fit. Opposite rays
    # eliminate the small unknown rotation of the telescope spider.
    signs = np.array([1, -1])
    dist = np.arange(r0, r1)
    t = np.r_[-dist, dist]
    off = np.arange(-11, 11.01, 0.25)
    vals = []
    for m in signs:
        u = c[0] + (t[:, None] - m * off[None, :]) / np.sqrt(2)
        v = c[1] + (m * t[:, None] + off[None, :]) / np.sqrt(2)
        z = map_coordinates(a, [v, u], order=1, cval=np.nan)
        sky = np.nanmedian(z[:, abs(off) > 8], axis=1)
        good = (np.nanmax(z, axis=1) > sky * 2) & np.all(np.isfinite(z), axis=1)
        p = np.maximum(z[good] - sky[good, None], 0)
        mid = np.zeros(len(p))
        for _ in range(5):
            w = np.exp(-0.5 * ((off - mid[:, None]) / 2.5) ** 2) * p
            mid = (w @ off) / w.sum(1)
        d = t[good]
        # Fit a line through opposing arms.
        use = np.isfinite(mid)
        for _ in range(3):
            b = np.polyfit(d[use], mid[use], 1)
            use = abs(np.polyval(b, d) - mid) < 0.4
        assert use.sum() > 40 and min(d[use]) < 0 < max(d[use])
        vals.append(b[1])
    return c + np.array([vals[1] - vals[0], sum(vals)]) / np.sqrt(2)


def frame(root, strict=False):
    path = C / (root + "_sx2.fits")
    with fits.open(path) as f:
        h = f["SCI"].header
        a = f["SCI"].data.astype(float) / h["EXPTIME"]
        dq = f["DQ"].data
        c = np.array([h["CRPIX1"], h["CRPIX2"]]) - 1
        assert h["BUNIT"] == "COUNTS" and f[0].header["ROOTNAME"].lower() == root
        xy = spike(a, c)
        xy2 = spike(a, c, 205, 292)
        a[((dq & (-1 if strict else ~16)) != 0) | (a <= 0)] = np.nan
        return a, [*xy, *xy2, h["ORIENTAT"], h["EXPTIME"], h["EXPSTART"]]


def combine(v, strict=False):
    tile = C / (v + ("-counts.npz" if strict else "-warm.npz"))
    if not tile.exists():
        planes, rec = zip(*(frame(f, strict) for f in ids(v)), strict=True)
        rec = np.array(rec)
        assert np.ptp(rec[:, 4]) < 0.01 and np.ptp(rec[:, :2], axis=0).max() < 0.4, (
            v,
            rec,
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            a = np.array(planes)
            med = np.nanmedian(a, axis=0)
            # Reject particle hits above the shot-noise envelope in the stack.
            err = np.sqrt((np.maximum(med, 0) + 0.1) / (4 * rec[:, 5, None, None]))
            a[abs(a - med) > 5 * err] = np.nan
            im = np.nanmean(a, axis=0)
        np.savez(tile, im=im.astype("f4"), rec=rec)
    with np.load(tile) as f:
        return f["im"], f["rec"]


def basis(theta):
    ang = np.deg2rad(theta)
    cs, sn = np.cos(ang), np.sin(ang)
    return np.array([[-cs, sn], [sn, cs]])


def blur(a, s):
    valid = np.isfinite(a)
    h = gaussian_filter(valid.astype(float), s)
    b = gaussian_filter(np.where(valid, a, 0.0), s)
    return np.where(h > 0.15, b / np.maximum(h, 0.15), np.nan)


def center(v, strict=False):
    # Common detector crop centered on each occulted star.
    im, t = combine(v, strict)
    xc, yc = t[:, :2].mean(0)
    y, x = np.mgrid[-326:327, -326:327]
    z = im.astype(float)
    if strict:
        z = np.where(np.isfinite(z), z, blur(z, 1.25))
    z = np.where(np.isfinite(z), z, 0.0)
    a = map_coordinates(z, [y + yc, x + xc], order=3)
    good = map_coordinates(
        np.isfinite(im).astype(float), [y + yc, x + xc], order=1, cval=0.0
    )
    a[good < (0.35 if strict else 0.98)] = np.nan
    return a, t[:, 4].mean()


def cube(group, strict=False):
    frames, ang = zip(*(center(v, strict) for v in SETS[group]), strict=True)
    return np.stack(frames), np.array(ang)


def adi(a, ang, external=None):
    y, x = np.mgrid[-326:327, -326:327]
    sky = np.stack([x, y]).reshape(2, -1)
    maps = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for j, b in enumerate(a):
            bank, theta = (a, ang) if external is None else external
            ok = np.abs((theta - ang[j] + 180) % 360 - 180) > 1.5
            assert ok.sum() >= 2
            ref = np.nanmedian(bank[ok], axis=0)
            u = b - ref
            valid = (
                (b > 0)
                & (ref > 0)
                & (ref < 25)
                & (abs(u) < 1.5)
                & (np.abs(y) > 20)
                & (abs(abs(y) - abs(x)) > 18)
            )
            w = np.where(valid, u, np.nan)
            v = blur(w, 0.9) - blur(w, 4.0)
            pix = basis(ang[j]) @ sky + 326
            maps.append(
                map_coordinates(v, [pix[1], pix[0]], order=1, cval=np.nan).reshape(
                    x.shape
                )
            )
        m = np.stack(maps)
    return m


y, x = np.mgrid[-326:327, -326:327]
r = np.hypot(y, x) * PIX


def weight(m):
    out = []
    for a in m:
        rms = np.sqrt(blur(np.minimum(a * a, 0.2**2), 10))
        out.append(np.where(np.isfinite(a), 1 / np.maximum(0.012, rms) ** 2, 0))
    return np.array(out)


def stack(m, w=None, l=0.065):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(m, axis=0)
        if w is None:
            w = np.isfinite(m) * 1.0
        im = med + np.nansum(np.clip(m - med, -l, l) * w, axis=0) / w.sum(0)
        return np.where(np.isfinite(m).sum(0) >= 0.61 * len(m), im, np.nan)


def score(im):
    good = (r > 1e4) & (r < 1.5e4) & np.isfinite(im)
    den = gaussian_filter(np.where(good, im**2, 0.0), 15) / np.maximum(
        0.1, gaussian_filter(good.astype(float), 15)
    )
    return np.where(good, im / np.maximum(0.0001, np.sqrt(den)), np.nan)


def fit(im, i, j):
    # Local quadratic interpolation, no orbit prior.
    patch = im[i - 1 : i + 2, j - 1 : j + 2]
    yy, xx = np.mgrid[-1:2, -1:2]
    t = np.linalg.lstsq(
        np.stack([xx * xx, yy * yy, xx * yy, xx, yy, xx**0], axis=-1).reshape(-1, 6),
        patch.ravel(),
        rcond=None,
    )[0]
    a, b, c, s, u, _v = t
    q = np.array([j, i]) - 326
    if np.isfinite(t).all() and a < 0 and 4 * a * b > c * c:
        delta = -np.linalg.solve([[2 * a, c], [c, 2 * b]], [s, u])
        if max(abs(delta)) <= 1:
            q = q + delta
    return q * PIX


def search(im, target):
    from scipy.ndimage import maximum_filter

    z = score(im)
    allpeaks = maximum_filter(np.nan_to_num(z, nan=-np.inf), size=5) == z
    hit = np.hypot(x * PIX - target[0], y * PIX - target[1]) <= 155
    i, j = np.unravel_index(np.nanargmax(np.where(hit, z, np.nan)), im.shape)
    return {
        "peak": fit(im, i, j),
        "snr": z[i, j],
        "rank": 1 + (z[allpeaks] > z[i, j]).sum(),
        "total": allpeaks.sum(),
        "above4": (z[allpeaks] > 4).sum(),
        "height": im[i, j],
    }


def plants():
    # In the same real halo, alternate subpixel phases and FWHM.
    rng = np.random.default_rng(7324)
    g, h = np.mgrid[-280:281:20, -280:281:20]
    xy = np.stack([h.ravel(), g.ravel()], axis=-1) + rng.uniform(-0.5, 0.5, (h.size, 2))
    rad = np.linalg.norm(xy, axis=-1) * PIX
    xy = xy[
        (rad > 10300) & (rad < 14700) & (np.linalg.norm(xy * PIX - CS, axis=-1) > 1200)
    ]
    return np.c_[xy, rng.choice([2.1, 2.8], len(xy))]


def inject(a, ang, flux=0.84):
    # Moffat beta=3, normalized within 5 pixels, before reference subtraction.
    b = a.copy()
    pt = plants()
    i, j = np.mgrid[-8:9, -8:9]
    for layer, theta in zip(b, ang, strict=True):
        for (cx, cy), fwhm in zip(
            pt[:, :2] @ basis(theta) + 326, pt[:, 2], strict=True
        ):
            u, v = round(cx), round(cy)
            rr = (i + v - cy) ** 2 + (j + u - cx) ** 2
            psf = (1 + rr * 4 * (2 ** (1 / 3) - 1) / fwhm**2) ** -3
            layer[v + i, u + j] += psf * flux / psf[rr <= 25].sum()
    return b


def recover(a, ang, base=None):
    if base is None:
        base = adi(a, ang)
    raw = stack(base, weight(base))
    sim = adi(inject(a, ang), ang)
    imp = stack(sim, weight(sim))
    z = score(imp)
    records = []
    for x0, y0, width in plants():
        i, j = np.rint([y0 + 326, x0 + 326]).astype(int)
        s = np.s_[i - 3 : i + 4, j - 3 : j + 4]
        if not np.isfinite(z[s]).all() or not np.isfinite(raw[s]).all():
            continue
        p, q = np.unravel_index(np.argmax(z[s]), (7, 7))
        k, l = i + p - 3, j + q - 3
        e, n = fit(imp, k, l) - np.array([x0, y0]) * PIX
        records.append([x0, y0, width, e, n, z[k, l], imp[i, j] - raw[i, j], raw[i, j]])
    return np.array(records)
