"""Sector-wise eclipse profiles and branch crossings in observed light."""

import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import find_peaks


def blind(t, y):
    from astropy.timeseries import BoxLeastSquares

    base = median_filter(y, size=301, mode="nearest")
    light = (y - base) / np.maximum(base, 0.25 * np.median(base))
    b = BoxLeastSquares(t, light)
    g = np.linspace(4, 1 / 0.06, 20001)
    p = b.power(1 / g[::-1], [0.005, 0.009, 0.015, 0.021], oversample=5)
    return float(p.period[np.argmax(p.power)])


def medbin(idx, flux, n):
    # Robustness to isolated discrepant cadences. Empty slices stay missing.
    sums = np.bincount(idx, minlength=n)
    sel = np.flatnonzero(sums)
    q = np.full(n, np.nan)
    if len(sel):
        first = np.cumsum(sums) - sums
        u = flux[np.lexsort((flux, idx))]
        q[sel] = (u[(first + sums // 2)[sel]] + u[(first + (sums - 1) // 2)[sel]]) / 2
    return q


def zero(t, y, p):
    a = (t - t[0]) / p
    # Normalize each orbit before stacking, to avoid a bias from slow trends.
    n = a.astype(int)
    level = medbin(n, y, n.max() + 1)
    rel = y / np.maximum(level[n], 0.25 * np.median(y))
    z = medbin(np.floor((a % 1) * 200).astype(int), rel, 200)
    k = np.argmin(np.convolve(np.tile(z, 3), np.ones(5), mode="same")[200:400])
    return t[0] + (k + 0.5) / 200 * p


def reduce(t, y, p, t0, center=0.0, inner=0.14, outer=0.22, core=0.020):
    a = (t - t0) / p - center
    m = np.rint(a).astype(int)
    phase = a - m
    i = m - m.min()
    n = i.max() + 1

    def median(l, r):
        ok = (phase >= l) & (phase < r)
        return medbin(i[ok], y[ok], n)

    lo = median(-outer, -inner)
    hi = median(inner, outer)
    f = (lo + hi) / 2
    d = f - median(-core, core)

    def wing(a, b):
        return f + (hi - lo) * (a + b) / 2 / (inner + outer) - median(a, b)

    u = wing(-0.10, -0.045)
    v = wing(0.045, 0.10)
    sel = np.isfinite(d)
    return np.column_stack(
        [t0 + p * (np.arange(n) + m.min() + center), f, d, u, v, hi - lo]
    )[sel]


def locate(x):
    t, f = x[:, :2].T
    q = np.percentile(f, 20)
    mad = 1.4826 * np.median(np.abs(np.diff(f) - np.median(np.diff(f))))
    sm = median_filter(f, 3, mode="nearest")
    threshold = max(0.5 * max(0, q), 6 * mad)
    cand, info = find_peaks(sm, prominence=threshold)
    kept = []
    for j in cand[np.argsort(-sm[cand])]:
        if all(abs(t[i] - t[j]) >= 4 for i in kept):
            kept.append(j)
    peaks = np.sort(kept).astype(int)
    bounds = [0, *peaks, len(t) - 1]
    out = []
    for k, b in enumerate(peaks):
        l, r = bounds[k], bounds[k + 2]
        a = l + np.argmin(sm[l:b])
        c = b + 1 + np.argmin(sm[b + 1 : r + 1])
        floor = max(sm[a], sm[c])
        amp = sm[b] - floor
        if amp <= 0:
            continue
        out.append((t[a], t[b], t[c], floor, amp))
    return out


GRID = np.arange(35, 76, 10) / 100


def crossings(x, event, grid=GRID):
    left, top, right, floor, amp = event
    t, f = x[:, :2].T
    mid = np.argmin(abs(t - top))
    z = (f - floor) / amp

    def branch(sign):
        i = np.arange(mid, len(x) if sign > 0 else -1, sign)
        i = i[(t[i] >= left - 1e-5) & (t[i] <= right + 1e-5)]
        data = np.full((len(grid), x.shape[1] - 2), np.nan)
        if len(i) < 2 or np.min(z[i]) >= 0.35 or np.max(z[i]) <= 0.75:
            return data
        for j, q in enumerate(grid):
            crossed = np.flatnonzero((z[i[:-1]] >= q) & (z[i[1:]] < q))
            if not len(crossed):
                continue
            h, k = i[crossed[0] : crossed[0] + 2]
            span = z[h] - z[k]
            if span > 0.45 or abs(t[k] - t[h]) > 0.65:
                continue
            a = (q - z[k]) / span
            data[j] = (x[h, 2:] * a + x[k, 2:] * (1 - a)) / amp
        return data

    return branch(-1), branch(1)


def compare(x, event, grid=GRID):
    rise, fall = crossings(x, event, grid)
    return rise - fall


def summary(d):
    return np.array(
        [
            np.median(v[np.isfinite(v)]) if np.isfinite(v).sum() >= 3 else np.nan
            for v in d.T
        ]
    )


def period(s):
    from obtain import Z

    return 0.0744993 if s in Z else 0.209937316


def eventstat(x, event):
    raw = compare(x, event)
    return np.r_[np.isfinite(raw[:, 0]).sum(), summary(raw)]


def controls(t, y, p, t0, ev):
    return np.array(
        [
            eventstat(reduce(t, y, p, t0, center=c), ev)[1]
            for c in np.arange(0.34, 0.67, 0.02)
        ]
    )
