"""Measure individual eclipse centers with a common sign convention and exposure integration."""

import numpy as np
from scipy.optimize import least_squares

P = 3.7762049
T = 59362.3272  # BJD minus 2,400,000. Reference used only for cycle numbering.
DAY = 1440.0
NOISE = 0.0001


def mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def shape(dt, half, alpha, cad):
    u = (dt[:, None] + cad * np.arange(-3, 4) / 7) / half
    return (np.maximum(1 - u * u, 0.0) ** alpha).mean(axis=1)


def profile_fit(t, y, cad, bench=False, baseline=2, span=1.0, shallow=False):
    w = (0.31 if bench else 0.36) * span
    ok = np.isfinite(y + t) & (np.abs(t) < w)
    t = t[ok]
    y = y[ok]
    if len(t) < 14:
        return None
    tuk = 0.03 if shallow else 0.06 if bench else 0.09
    left, right = (t < -tuk).sum(), (t > tuk).sum()
    if min(left, right) < 3:
        return None
    mid = abs(t) < (0.16 if bench else 0.195)
    if mid.sum() < 4:
        return None
    y = y / np.nanpercentile(y, 80)
    scale = max(NOISE, mad(np.diff(y[~mid])) / np.sqrt(2))
    basis = np.stack([(t / w) ** i for i in range(baseline + 1)], axis=1)
    base = (
        np.linalg.lstsq(basis[~mid], y[~mid], rcond=None)[0]
        if (~mid).sum() > 6
        else np.r_[1.0, np.zeros(baseline)]
    )
    expected = 0.13 if bench else 0.054 if shallow else 0.14
    shift = np.clip(
        np.mean(t[mid][np.argsort(y[mid] - basis[mid] @ base)[: max(2, mid.sum() // 6)]]),
        -0.05,
        0.05,
    )
    depth = np.clip(np.percentile((basis @ base - y)[mid], 90), 0.0005, 0.46)
    x0 = np.r_[shift, expected, depth, 1.6, base]

    def fun(z):
        dx, h, d, k = z[:4]
        return (y - basis @ z[4:] + d * shape(t - dx, h, k, cad)) / scale

    b = [
        [-0.09, 0.015 if shallow else 0.058, 0.0, 1.08] + [-np.inf] * len(base),
        [0.09, 0.10 if shallow else 0.23, 0.55, 2.75] + [np.inf] * len(base),
    ]
    sol = least_squares(fun, x0, bounds=b, loss="soft_l1", f_scale=3.0, max_nfev=140, x_scale="jac")
    if not sol.success:
        return None
    dx, h, d, k = sol.x[:4]
    scatter = max(1, mad(sol.fun))
    pinv = np.linalg.pinv(sol.jac)
    noise = np.linalg.norm(pinv, axis=1) * scatter
    z = (t - dx) / h
    cov0, cov1 = [
        np.sum((sign * z > 0.2) & (sign * z < 0.95)) * cad / (0.75 * h) for sign in [-1, 1]
    ]
    wing = min(cov0, cov1)
    norm = np.mean(np.abs(sol.fun) > 5 * scatter)
    valid = wing > 0.60 and d > 5 * noise[2] and abs(dx) < 0.087 and norm < 0.12
    return np.array(
        [
            dx * DAY,
            noise[0] * DAY,
            h * DAY,
            d / sol.x[4],
            k,
            noise[2],
            scatter * scale,
            wing,
            norm,
            int(valid),
            len(t),
        ]
    )


def clock(a, bench=False):
    if not bench:
        return T, P / 2
    # Find the phase empirically. No published event centers enter the fit.
    t, y = a[:2]
    ok = (a[7] == 0) & np.isfinite(t + y)
    period = 1.792 / 2
    t0 = np.floor(t[ok].min())
    n = 100
    b = (np.mod((t[ok] - t0) / period, 1) * n).astype(int)
    j = np.nanargmin([np.nanmedian(y[ok][b == k]) for k in range(n)])
    return t0 + period * (j + 0.5) / n, period


def catalog(s, a, col=1, baseline=2, span=1.0, quality=True):
    bench = s == 76
    t = a[0]
    use = (a[7] == 0) if quality else ((a[7].astype(int) & ~2048) == 0)
    t0, p = clock(a, bench)
    cad = round(np.nanmedian(np.diff(t)) * 86400) / 86400
    out = []
    for j in range(
        int(np.ceil((np.nanmin(t) - t0) / p)), int(np.floor((np.nanmax(t) - t0) / p)) + 1
    ):
        ref = t0 + p * j
        m = use & (abs(t - ref) < 0.48)
        r = profile_fit(t[m] - ref, a[col, m], cad, bench, baseline, span, s == 13)
        out.append([s, j, ref, *(r if r is not None else np.full(11, np.nan))])
    return np.array(out)
