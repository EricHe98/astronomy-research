"""Measure two-dimensional motion of dust absorption on independent images."""

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.signal import fftconvolve

REF = 2014.75
MODEL = 1080.0
STEP = 0.05
HALF = 48
Y, X = np.mgrid[-HALF : HALF + 1, -HALF : HALF + 1]


def prep(a, sig=1.3, outer=9, negative=True):
    mask = np.isfinite(a)
    v = np.where(mask, a, 0.0)

    def smooth(z):
        w = gaussian_filter(mask.astype(float), z)
        return gaussian_filter(v, z) / np.maximum(w, 0.001), w

    bg, cov = smooth(outer)
    high, frac = smooth(sig)
    val = bg - high
    if negative:
        val = np.maximum(val, 0.0)
    good = (frac > 0.87) & (cov > 0.70)
    return np.stack([good, good * val, good * val**2])


def corr(x, y, scale, extent):
    # Local weighted correlation with means, variances and coverage recomputed
    # at every lag, normalizing only over the common valid area.
    weight = np.exp(-0.5 * (X**2 + Y**2) / scale**2)
    weight[X**2 + Y**2 > (2.35 * scale) ** 2] = 0.0
    z = (x * weight)[:, ::-1, ::-1]
    k = fftconvolve(
        z[[0, 0, 0, 1, 2, 1]], y[[0, 1, 2, 0, 0, 1]], mode="same", axes=(-2, -1)
    )
    h = slice(HALF - extent, HALF + extent + 1)
    n, sy, sy2, sx, sx2, sxy = k[:, h, h]
    area = n / weight.sum()
    n = np.maximum(n, 1)
    den = np.sqrt(np.maximum(sx2 - sx * sx / n, 0) * np.maximum(sy2 - sy * sy / n, 0))
    r = (sxy - sx * sy / n) / np.maximum(den, 1e-20)
    return np.where((area >= 0.78) & (den > 1e-14), r, -2), area


def peak(r):
    j, i = np.unravel_index(r.argmax(), r.shape)
    p = r[j, i]
    if min(i, j) < 1 or max(i, j) >= len(r) - 1 or p < -0.5:
        return np.full(2, np.nan), p
    b = r[j - 1 : j + 2, i - 1 : i + 2]
    if b.min() < -1:
        return np.full(2, np.nan), p
    dx = (b[1, 2] - b[1, 0]) / 2
    dy = (b[2, 1] - b[0, 1]) / 2
    dxy = (b[2, 2] + b[0, 0] - b[2, 0] - b[0, 2]) / 4
    h = np.array([[2 * p - b[1, 0] - b[1, 2], -dxy], [-dxy, 2 * p - b[0, 1] - b[2, 1]]])
    if np.linalg.det(h) <= 0:
        return np.full(2, np.nan), p
    delta = np.linalg.solve(h, [dx, dy])
    if np.max(abs(delta)) > 1:
        return np.full(2, np.nan), p
    return (np.array([i, j]) - len(r) // 2 + delta) * STEP, p


def match(a, b, radius, extent=16, size=1.0, **options):
    scale = size * np.clip(radius + 0.15, 0.40, 0.76) / STEP
    f, g = prep(a.astype(float), **options), prep(b.astype(float), **options)
    ra, ca = corr(f, g, scale, extent)
    rb, cb = corr(g, f, scale, extent)
    da, pa = peak(ra)
    db, pb = peak(rb)
    return np.r_[
        (da - db) / 2, min(pa, pb), np.linalg.norm(da + db), min(ca.max(), cb.max())
    ]


def measure(x, y, radii, **opts):
    return np.array(
        [match(a, b, r, **opts) for a, b, r in zip(x, y, radii, strict=True)]
    )


def accepted(z, rmin=0.75, back=0.08):
    return (z[:, 2] >= rmin) & (z[:, 3] < back)


def fit(x, y):
    dx = x - x.mean(0)
    dy = y - y.mean(0)
    slope = (dx * dy).sum() / (dx * dx).sum()
    return slope, y.mean(0) - slope * x.mean(0)


def vectors(x, d, t0, t1):
    # Measured residual is in an expanding coordinate system. Undo the scale
    # at the two epochs to recover the absolute displacement on the sky.
    k = np.asarray((t0 - MODEL) * (t1 - MODEL) / (REF - MODEL) ** 2 / (t1 - t0))
    return (x / (REF - MODEL) + d * k[..., None]) * 1000


def artificial(xy, a, b, t0, t1, rad, year, seed=683, depth=1.0, motion=None):
    """Place moving asymmetric absorbers on offset real backgrounds."""
    rng = np.random.default_rng(seed)
    dt = t1 - t0
    true = xy / (REF - year) if motion is None else motion
    residual = (true - xy / (REF - MODEL)) * np.asarray(
        dt * (REF - MODEL) ** 2 / ((t0 - MODEL) * (t1 - MODEL))
    )[..., None]
    out = []
    for i, (ref, tgt) in enumerate(zip(a, b, strict=True)):
        if not (np.isfinite(ref).any() and np.isfinite(tgt).any()):
            out.append([np.nan, np.nan, -2, np.nan, 0])
            continue
        angle = rng.uniform(0, 2 * np.pi)
        off = rng.uniform(-0.18, 0.18, 2)
        scale = np.clip(rad[i] * rng.uniform(0.52, 0.96), 0.13, 0.47)
        ratio = rng.uniform(0.53, 1.0)
        tau = depth * rng.uniform(0.09, 0.32)

        def implant(im, z, mul, blur, angle=angle, scale=scale, ratio=ratio, tau=tau):
            u = X * STEP - z[0]
            v = Y * STEP - z[1]
            ma = (u * np.cos(angle) + v * np.sin(angle)) / scale
            mi = (v * np.cos(angle) - u * np.sin(angle)) / (scale * ratio)
            coat = np.exp(-0.5 * (ma**2 + mi**2)) + 0.38 * np.exp(
                -((ma - 1) ** 2 + (mi + 0.8) ** 2)
            )
            return im - np.nanmedian(im) * mul * tau * gaussian_filter(coat, blur)

        out.append(
            match(
                implant(ref, off, 1, 1.1),
                implant(tgt, off + residual[i], rng.uniform(0.63, 1.2), 0.83),
                rad[i],
            )
        )
    return np.array(out), residual


def summarize(p, x, group, t0, t1, ok):
    v = vectors(x, p[:, :2], t0, t1)
    slope, b = fit(x[ok], v[ok])
    loo = np.array(
        [
            fit(x[ok & (group != k)], v[ok & (group != k)])[0]
            for k in np.unique(group[ok])
        ]
    )
    return np.array(
        [
            ok.sum(),
            len(loo),
            slope,
            loo.std() * np.sqrt(len(loo) - 1),
            REF - 1000 / slope,
            *b,
            loo.min(),
            loo.max(),
        ]
    )
