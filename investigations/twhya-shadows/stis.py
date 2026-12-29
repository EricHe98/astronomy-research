"""Registration on STIS diffraction spikes without reference to the disk angles."""

import warnings

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, spline_filter
from scipy.optimize import least_squares

N = 85
Y, X = np.mgrid[-N : N + 1, -N : N + 1]
R = np.hypot(X, Y)
DIST = 60.14
SCALE = 0.05077


def median(x, axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(x, axis=axis)


def fill(a):
    good = np.isfinite(a)
    return np.where(
        good,
        a,
        gaussian_filter(np.where(good, a, 0), 1)
        / np.maximum(gaussian_filter(good.astype(float), 1), 1.0e-6),
    )


def peak_center(a):
    # Two opposing arms per diffraction spike. Fit their ridges together for a center and slope.
    out = []
    for sign in [1, -1]:
        x = np.r_[-61:-18, 19:62]
        offset = np.arange(-7, 8)
        y = x[:, None] * sign + offset
        strips = a[N + y, N + x[:, None]]
        score = median(strips * abs(x[:, None]), axis=0)
        off = offset[np.nanargmax(score)]
        sel = abs(offset - off) <= 3
        bg = median(strips[:, ~sel], axis=1)
        v = np.maximum(0, strips[:, sel] - bg[:, None])
        v = v**2
        centroid = np.nansum(v * offset[sel], axis=1) / np.maximum(
            np.nansum(v, axis=1), 1.0e-10
        )
        ok = (
            (np.isfinite(v).sum(1) >= 6)
            & (abs(centroid - off) < 2)
            & (np.nansum(v, axis=1) > 0)
        )
        fit = least_squares(
            lambda p, xx=x[ok], yy=centroid[ok]: p[0] + p[1] * xx - yy,
            [off, 0],
            loss="soft_l1",
            f_scale=0.2,
        )
        assert fit.success and ok.sum() > 32
        out.append([fit.x[0], sign + fit.x[1]])
    b, m = np.array(out).T
    xc = (b[1] - b[0]) / (m[0] - m[1])
    return np.array([xc, b[0] + m[0] * xc])


def fit(a, ref):
    x, y = peak_center(a)
    x0, y0 = peak_center(ref)
    # Fit a multiplicative scale and displacement on all four spike shafts.
    u = X - x
    v = Y - y
    r = np.hypot(u, v)
    on = (abs(abs(u) - abs(v)) < 5) & (r > 26) & (r < 77) & np.isfinite(a)
    sp = spline_filter(fill(ref))

    def intensity(dx, dy):
        return map_coordinates(
            sp, [N + Y[on] + dy, N + X[on] + dx], order=3, prefilter=False
        )

    ar = a[on]
    base = np.array([x0 - x, y0 - y])
    scale = np.median(ar * r[on] ** 2) / np.median(intensity(*base) * r[on] ** 2)

    def loss(p):
        return (
            (ar - intensity(*p[:2]) * p[2]) * r[on] ** 2 - p[3] - p[4] * (r[on] - 50)
        ) / (scale * 1000)

    f = least_squares(loss, [*base, scale, 0, 0], loss="soft_l1", f_scale=0.5)
    assert f.success
    dx, dy, k = f.x[:3]
    return np.array([x, y, dx, dy, k, np.std(loss(f.x))])


def residual(
    a, ref, fit_result, dk=0, shift=(0.0, 0.0), margin=0, bar=False, strict=False
):
    x, y, dx, dy, k, _ = fit_result
    coord = [N + Y + dy + shift[1], N + X + dx + shift[0]]
    # Frozen fit uses a filled cubic spline. Also test linear interpolation
    # only where all contributing comparison-star pixels are valid.
    model = map_coordinates(fill(ref), coord, order=1 if strict else 3)
    support = map_coordinates(np.isfinite(ref).astype(float), coord, order=1)
    u = X - x
    v = Y - y
    clear = (
        (abs(Y + 0.09 * X) > 7 + margin) & ~((X > 34) & (abs(Y) < 15 + margin))
        if bar
        else (abs(X) > 13 + margin)
    )
    ok = (
        clear
        & (abs(abs(u) - abs(v)) > 4.6 + margin)
        & (R < 72)
        & (support > (1 - 1e-8 if strict else 0.66))
    )
    return np.where(ok, a - (1 + dk) * k * model, np.nan)


PA = np.arange(2.5, 360.0, 5.0)
RINGS = [88, 141]


def wrap(x):
    return (x + 180) % 360 - 180


def profile(d, p, theta, rho, halfwidth=2.5):
    u = X - p[0]
    v = Y - p[1]
    r = np.hypot(u, v)
    angle = (theta + np.rad2deg(np.arctan2(-u, v))) % 360
    a = (abs(r - rho / DIST / SCALE) < halfwidth) & np.isfinite(d)
    val = (d * r**2)[a]
    idx = np.floor(angle[a] / 5.0).astype(int)
    return np.array(
        [
            median(val[idx == j]) if np.count_nonzero(idx == j) >= 4 else np.nan
            for j in range(72)
        ]
    )


def pool(profs):
    # Normalize using overlap to avoid roll-dependent brightness jumps across a mask.
    ref = profs[0]
    out = []
    for v in profs:
        out.append(v / median(v / ref))
    combined = median(np.array(out), 0)
    return combined / median(combined)


def smooth(a, sigma=12):
    w = np.exp(-0.5 * (wrap(PA[:, None] - PA) / sigma) ** 2)
    wt = w @ np.isfinite(a).astype(float)
    return np.where(
        wt > w.sum(1) * 0.3, (w @ np.nan_to_num(a)) / np.maximum(wt, 0.01), np.nan
    )


def two_minima(a):
    # No phase priors. Pairs must be at least one shadow width apart.
    sm = smooth(a)
    v = sm.copy()
    i = np.nanargmin(v)
    v[abs(wrap(PA - PA[i])) < 90] = np.nan
    j = np.nanargmin(v)
    return sorted([PA[i], PA[j]])


def sectors(a, centers=(0, 110, 236), angle=25):
    return np.array([median(a[abs(wrap(PA - c)) <= angle]) for c in centers])
