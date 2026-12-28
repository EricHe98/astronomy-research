"""Matched translation of two shock cutouts. No velocity or PA in the search."""

import numpy as np
from scipy import ndimage as nd
from scipy.optimize import minimize
from scipy.signal import fftconvolve

from register import AXIS, CROSS, DX


def correlate(z, dx, r, smooth=0.038, detrend=0.26, part=None):
    # Bright isolated knots or extended arcs. Correlate a disk in epoch 1
    # with shifted pixels in epoch 2 and re-fit the local background and scale.
    a, b = z.astype(float)
    u = (np.arange(len(a)) - len(a) // 2) * dx
    x, y = np.meshgrid(u, u)
    mask = np.hypot(x, y)
    weight = np.clip(4 * (1 - mask / r), 0, 1)
    if part is not None:
        d = part[0] * x + part[1] * y
        weight *= np.clip(0.5 + d / (r * 0.22), 0, 1)
    ok = np.isfinite(z)
    frac = np.mean(ok[:, mask <= r])
    if frac < 0.9:
        return np.full(6, np.nan)

    def remove(v):
        if not np.all(np.isfinite(v)):
            idx = nd.distance_transform_edt(
                ~np.isfinite(v), return_indices=True, return_distances=False
            )
            v = v[tuple(idx)]
        q = nd.gaussian_filter(v, smooth / dx)
        return q - nd.gaussian_filter(v, detrend / dx) if detrend else q

    a, b = remove(a), remove(b)
    weight /= weight.sum()
    a -= np.sum(weight * a)
    norm = np.sqrt(np.sum(weight * a * a))

    # Compute a full integer-shift map, then interpolate the best solution.
    def conv(k, t):
        return fftconvolve(t, k[::-1, ::-1], mode="same")

    s0 = conv(weight, b)
    s2 = conv(weight, b * b)
    score = conv(weight * a, b) / (norm * np.sqrt(np.maximum(1e-14, s2 - s0 * s0)))
    score[np.maximum(abs(x), abs(y)) > 0.35] = -np.inf
    m, n = np.unravel_index(np.argmax(score), score.shape)
    center = np.array([u[n], u[m]])
    peak = score[m, n]
    secondary = score[np.hypot(x - center[0], y - center[1]) > 0.14].max()
    j, i = np.nonzero(weight > 0)
    w = weight[j, i]
    f = a[j, i]
    spline = nd.spline_filter(b)

    def objective(v):
        shift = nd.map_coordinates(
            spline, [j + v[1], i + v[0]], order=3, prefilter=False
        )
        shift -= np.sum(w * shift)
        return -np.sum(w * f * shift) / (norm * np.sqrt(np.sum(w * shift**2)))

    fit = minimize(
        objective,
        center / dx,
        method="L-BFGS-B",
        bounds=[(-0.35 / dx, 0.35 / dx)] * 2,
        tol=1e-11,
    )
    if not fit.success:
        # Finite-difference line searches can stall at the precision of the peak.
        fit = minimize(
            objective,
            center / dx,
            method="Nelder-Mead",
            bounds=[(-0.35 / dx, 0.35 / dx)] * 2,
            tol=1e-7,
        )
    if not fit.success or not np.isfinite(fit.fun) or -fit.fun < peak - 1e-8:
        raise ArithmeticError(fit.message)
    return np.r_[fit.x * dx, -fit.fun, peak - secondary, norm, frac]


def basis(i):
    sign = -1 if i < 2 else 1
    return sign * np.array([AXIS, CROSS])


def fit_all(pair, band, i):
    dx = DX[band]
    r = 0.75 if i < 7 else 1.3
    trials = [
        {},
        {"r": r * 0.75},
        {"r": r * 1.25},
        {"smooth": 0.07},
        {"smooth": 0.018},
        {"detrend": 0.45},
        {"detrend": None},
    ]
    trials.extend({"part": k} for k in [AXIS, -AXIS, CROSS, -CROSS])
    return np.stack([correlate(pair, dx, **({"r": r} | kw)) for kw in trials])


def gradient_test(stamps, band, primary):
    """Retrospective. Can a smooth brightness change mimic a closing gap?

    Fixed target pixels. Fit raw surface brightness after mild smoothing, allowing
    a tilted background and spatially varying gain in each bow. Equal weight per
    bow after dividing residual power by the variance of that target stamp.
    """
    dx = DX[band]
    n = stamps.shape[-1]
    y, x = (np.indices((n, n)) - n // 2) * dx
    wt = np.clip(4 * (1 - np.hypot(x, y) / 1.3), 0, 1)
    j, i = np.nonzero(wt)
    root = np.sqrt(wt[j, i])
    plane = np.column_stack([np.ones_like(i), x[j, i], y[j, i]]) * root[:, None]
    smooth = nd.gaussian_filter(stamps.astype(float), (0, 0, 0.038 / dx, 0.038 / dx))
    sources = [nd.spline_filter(k[0]) for k in smooth]
    targets = smooth[:, 1, j, i]
    norms = np.sum(
        wt[j, i]
        * (targets - np.average(targets, weights=wt[j, i], axis=1)[:, None]) ** 2,
        axis=1,
    )

    def score(par):
        a, b, c, *gap = par
        loss = 0.0
        for k, axial, side in [(0, a + (gap[0] if gap else 0), b), (1, a, c)]:
            sx, sy = (axial * AXIS + side * CROSS) / dx
            shifted = nd.map_coordinates(
                sources[k], [j - sy, i - sx], order=3, prefilter=False
            )
            design = np.column_stack([plane, shifted[:, None] * plane])
            data = targets[k] * root
            r = data - design @ np.linalg.lstsq(design, data, rcond=None)[0]
            loss += r @ r / norms[k]
        return loss / 2

    axial = primary @ AXIS
    transverse = primary @ CROSS
    start = np.r_[axial[1], transverse, axial[0] - axial[1]]

    def solve(x):
        fit = minimize(
            score, x, method="L-BFGS-B", bounds=[(-0.35, 0.35)] * len(x), tol=1.0e-10
        )
        if not fit.success:
            raise ArithmeticError(fit.message)
        return fit

    free = solve(start)
    fixed = min(
        (solve(np.r_[v, transverse]) for v in [*axial, axial.mean(), 0.0]),
        key=lambda fit: fit.fun,
    )
    return np.array([fixed.fun, free.fun, free.x[-1]])
