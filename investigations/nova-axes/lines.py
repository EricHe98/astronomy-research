"""Obtain velocities directly from Gaia's normalized transit spectra."""

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

W = 846.0 + np.arange(961) * 0.025
CVEL = 299792.458
GRID = np.arange(-180.0, 100.1, 1.0)


def window(part="clean"):
    k = (W >= 847.3) & (W <= 869.55)
    if part != "all":
        for wave, width in [
            (850.036, 0.94),
            (854.444, 1.08),
            (866.452, 1.12),
            (859.839, 0.73),
            (862.1, 0.62),
            (864.8, 0.40),
            (848.3, 0.25),
        ]:
            k &= abs(W - wave) > width
        if part == "blue":
            k &= W < 858.8
        if part == "red":
            k &= W >= 858.8
    return k


def template(y, rv):
    values = []
    for f, v in zip(y, rv):
        if not np.isfinite(v):
            continue
        ok = np.isfinite(f)
        values.append(CubicSpline(W[ok], f[ok], extrapolate=False)(W * (1 + v / CVEL)))
    a = np.ma.median(np.ma.masked_invalid(values), axis=0).filled(np.nan)
    ok = np.isfinite(a)
    return np.interp(W, W[ok], a[ok])


def correlate(y, err, temp, part="clean"):
    keep = window(part)
    # Subtract a slowly varying local continuum before computing shifts.
    B = CubicSpline(W, temp)(W[None, :] / (1 + GRID[:, None] / CVEL))
    B -= gaussian_filter1d(B, 9, axis=1)
    B = B[:, keep]
    out = []
    for f, s in zip(y, err):
        good = np.isfinite(f + s) & (s > 0)
        a = np.interp(W, W[good], f[good])
        if part != "all":
            a = np.clip(a, 0.4, 1.1)
        y0 = (a - gaussian_filter1d(a, 9))[keep]
        wt = np.where(good[keep], 1 / np.maximum(0.01, s[keep]) ** 2, 0.0)
        norm = (B * B) @ wt
        dot = B @ (wt * y0)
        score = dot / np.sqrt(norm)
        j = score.argmax()
        m = np.arange(max(0, j - 2), min(len(GRID), j + 3))
        aa, bb, cc = np.polyfit(GRID[m] - GRID[j], score[m] ** 2, 2)
        delta = np.clip(-bb / (2 * aa), -1.0, 1.0)
        out.append([GRID[j] + delta, 1 / np.sqrt(max(-aa, 1.0e-6)), score[j], dot[j] / norm[j]])
    return np.array(out)


def rvfit(t, v, s, p, tc):
    phase = (t - tc) * np.pi * 2 / p
    X = np.c_[np.cos(phase), np.sin(phase), np.ones(len(t))]
    b = np.linalg.lstsq(X / s[:, None], v / s, rcond=None)[0]
    r = (v - X @ b) / s
    return np.array(
        [np.hypot(*b[:2]), np.arctan2(-b[0], b[1]) / (2 * np.pi), b[2], r @ r, np.std(r * s)]
    )


def blind(t, v, s):
    f = np.linspace(0.001, 0.01, 2200)
    H = 2 * np.pi * (t - t.mean()) * f[:, None]
    A = np.stack([np.ones_like(H), np.sin(H), np.cos(H)], -1) / s[None, :, None]
    Q = np.linalg.qr(A)[0]
    L = Q.swapaxes(1, 2)
    y = v / s
    y = y - (1 / s) * np.average(v, weights=s**-2)
    z = np.sum((L @ y) ** 2, axis=1)
    j = np.argmax(z)
    return 1 / f[j], z[j], y @ y


def groups(times, values):
    m = np.cumsum(np.diff(times, prepend=times[0]) > 7.0)
    y = np.c_[times, values]
    return np.array([np.median(y[m == i], axis=0) for i in np.unique(m)])


def self_vel(t, y, e, v):
    a = np.empty(len(t))
    for f in (0, 1):
        # Cross-fit by entire visit clusters to limit template self-correlation.
        b = np.cumsum(np.diff(t, prepend=t[0]) > 7.0) % 2 == f
        a[b] = correlate(y[b], e[b], template(y[~b], v[~b]))[:, 0]
    return a


def measure(t, y, e, tmp, v=None):
    z = correlate(y, e, tmp)
    b = self_vel(t, y, e, v if v is not None else z[:, 0])
    return np.c_[t, z, b, *[correlate(y, e, tmp, part)[:, 0] for part in ["blue", "red", "all"]]]


def release():
    from obtain import rvinput

    tt, yy, ee, vv = rvinput("T")
    tmp = template(yy, vv)
    t, y, e, _ = rvinput("RS")
    q = measure(t, y, e, tmp)
    tc = self_vel(tt, yy, ee, vv)
    v, vy, ve, _ = rvinput("V")
    return dict(RS=q, T=np.c_[tt, tc, vv], V=np.c_[v, correlate(vy, ve, tmp)])


def rvtrial(t, v, s, p, tc, n=4096):
    # One draw per independent dated group, searching every frequency in every trial.
    rng = np.random.default_rng(19508)
    f = np.linspace(0.001, 0.01, 2200)
    H = 2 * np.pi * (t - t.mean()) * f[:, None]
    A = np.stack([np.ones_like(H), np.sin(H), np.cos(H)], -1) / s[None, :, None]
    L = np.linalg.qr(A)[0][:, :, 1:].transpose(0, 2, 1).reshape(-1, len(t))

    def top(y):
        c = ((y / s) @ L.T).reshape(len(y), -1, 2)
        return np.sum(c * c, axis=2).max(axis=1)

    z = top(v[None, :])[0]
    x = rvfit(t, v, s, p, tc)
    r = v - x[2] - x[0] * np.sin(2 * np.pi * ((t - tc) / p - x[1]))
    y = rng.permuted(np.tile(v, (n, 1)), axis=1)
    sims = rng.choice([-1, 1], size=y.shape) * r
    K, d, _, _, _ = np.array([rvfit(t, v + h, s, p, tc) for h in sims]).T
    count = sum(int((top(b) >= z - 1.0e-7).sum()) for b in np.array_split(y, 32))
    j = np.array([rvfit(t[m], v[m], s[m], p, tc) for m in ~np.eye(len(t), dtype=bool)])
    return (
        count,
        np.std([K, d], axis=1),
        np.std(j[:, :2], axis=0) * np.sqrt(len(j) - 1),
        j[:, 0].min(),
        j[:, 0].max(),
    )
