"""Compare Gaia scans with the actual oxygen and H-alpha images in GO 14787."""

import numpy as np
from scipy.ndimage import maximum_filter

from archive import XY, wfc3
from model import loss, mixture
from scans import K

SCALE = np.arange(25, 226, 1) / 100
R = 20
Y, X = np.mgrid[-R : R + 1, -R : R + 1]


def center(z, r=8):
    ok = np.hypot(X, Y) <= r
    wt = np.maximum(z, 0) * ok
    return np.array([np.sum(X * wt), np.sum(Y * wt)]) / wt.sum()


def stamps(key, band):
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(wfc3(key, band)) as h:
        y = np.nan_to_num(h["SCI"].data).astype(float)
        w = WCS(h["SCI"].header)
        mat = w.pixel_scale_matrix * 3.6e6
        np.testing.assert_allclose(mat, np.diag([-39.62, 39.62]), atol=0.002)
        x0, y0 = w.world_to_pixel_values(*XY[key])
        assert h[0].header["FILTER"] == f"F{band}N"
    # HAP absolute registration can be off by several pixels. Find the nova
    # within 1.2 arcsec and recentre a box on its extended light.
    ya, xa = np.nonzero((y == maximum_filter(y, size=15)) & (y > 0.1))
    valid = (xa >= R) & (xa < y.shape[1] - R) & (ya >= R) & (ya < y.shape[0] - R)
    xa, ya = xa[valid], ya[valid]
    sep = np.hypot(xa - x0, ya - y0)
    order = np.argsort(-y[ya, xa])
    j = next(i for i in order if sep[i] < 30)
    x, yc = xa[j], ya[j]

    def cut(a, b):
        v = y[b + Y, a + X]
        return v - np.median(v[np.hypot(X, Y) > 16])

    dx, dy = np.rint(center(cut(x, yc), 12)).astype(int)
    target = cut(x + dx, yc + dy)
    stars = []
    pos = [(x + dx, yc + dy)]
    for i in order:
        if sep[i] < 45:
            continue
        star = cut(xa[i], ya[i])
        outer = np.hypot(X, Y) > 5
        scatter = np.std(star[np.hypot(X, Y) > 12])
        if star[R, R] < 25 * scatter or np.max(star[outer]) > 0.15 * star[R, R]:
            continue
        if not 4 < star[np.hypot(X, Y) < 4].sum() / star[R, R] < 14:
            continue
        if np.linalg.norm(center(star, 4)) > 0.95:
            continue
        stars.append(star)
        pos.append((xa[i], ya[i]))
        if len(stars) == 8:
            break
    assert len(stars) >= 3 and target.max() > 0
    return np.array([target, *stars], dtype=np.float32), np.array(pos)


def transform(stack, angle, aperture=12, psf=True):
    """Projected sky Fourier transform divided by the field-star response.

    Keep the measured asymmetry. Positions in the stamp are east-left,
    north-up. The orientation is in degrees east of north.
    """
    f = np.linspace(0, 0.011, 201)
    phi = np.deg2rad(angle)
    sky = 39.62 * (Y * np.cos(phi) - X * np.sin(phi))
    ok = np.hypot(X, Y) <= aperture
    z = stack[:, ok].astype(float)
    z /= z.sum(1, keepdims=True)
    origin = z @ sky[ok]
    g = (z @ np.exp(2j * np.pi * sky[ok, None] * f)) * np.exp(
        -2j * np.pi * origin[:, None] * f
    )
    resp = np.median(g[1:].real, 0) + 1j * np.median(g[1:].imag, 0)
    # Regularize the UVIS resolution limit. Never amplify the noise by more than 10.
    resp = np.maximum(resp.real, 0.1) + 1j * resp.imag
    return f, g[0] / resp if psf else g[0]


def project(d, use, stack, aperture=12, psf=True, rotate=0):
    h = []
    for angle, length in zip(d["pa"][use], d["len"][use], strict=True):
        f, g = transform(stack, angle + rotate, aperture, psf)
        u = SCALE[:, None] * K / length
        # Short-window stress tests stop at the highest sampled frequency.
        h.append(np.interp(u, f, g))
    return np.asarray(h)


def fit(d, use, stack, **kwargs):
    b = project(d, use, stack, **kwargs)
    p = d["lsf"][use]
    return mixture(d["v"][use], p, p[:, None, :] * b)


def groups(day):
    return np.cumsum(np.r_[False, np.diff(day) > 5])


def weights(day):
    k = groups(day)
    w = 1 / np.bincount(k)[k]
    return w / w.sum()


def growth(q, age, w):
    """Time-stationary best, age-scaled best and two HST forecasts."""
    assert age.min() >= SCALE.min() and age.max() <= SCALE.max()
    c = loss(q)
    rigid = w @ c
    static = rigid.min()
    fixed = rigid[np.argmin(abs(SCALE - 1))]
    linear = np.array([np.interp(t, SCALE, l) for t, l in zip(age, c, strict=True)])
    return np.array(
        [SCALE[rigid.argmin()], fixed, static, w @ linear, static - w @ linear]
    )


def report(d, use, stack):
    q, b, c = fit(d, use, stack)
    j = q.argmin(1)
    t = d["age"][use]
    day = d["day"][use]
    k = groups(day)
    print("Static scale, fixed loss, static best loss, forecast loss and gain")
    print("equal scans", growth(q, t, np.ones(len(q)) / len(q)).round(4))
    w = weights(day)
    print("groups", growth(q, t, w).round(4))
    season = np.floor((day - 57023) / 365.25)
    for y in np.unique(season):
        m = season != y
        if m.sum():
            print("omit", 2015 + y, growth(q[m], t[m], weights(day[m])).round(4))
    for i in np.unique(k):
        z = k == i
        print(
            int(np.median(day[z])),
            z.sum(),
            "predicted, fitted scale, fraction, resid",
            np.median(
                np.column_stack(
                    (t, SCALE[j], b[np.arange(len(t)), j], np.sqrt(q.min(1)))
                )[z],
                0,
            ).round(3),
        )
    return q, b, c
