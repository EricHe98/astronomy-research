"""Visit-wise comparison of the forecast with an unchanged crossing."""

import numpy as np
from model import PAPER, BASE, TESS, K, profile, signal
from functools import lru_cache

ANCHOR = np.array([4.2431, 4.5905])


def spec(e):
    j, _, t0, err, b, d = PAPER[PAPER[:, 1] == e][-1]
    j = int(j)
    return j, ANCHOR[j], d - BASE[j, 1], t0


def residualized(x, order=1):
    return np.linalg.qr(np.vander(x / 9, order + 1, increasing=True))[0]


def scores(x, y, dt, e, scales, limb=TESS, geometry="chord", order=1, fixed=False):
    # Input is one or more light curves, in ppt. Return chi^2 improvements over a straight line.
    j, d, change, _ = spec(e)
    Q = residualized(x, order)
    y = np.atleast_2d(y)
    r = y - (y @ Q) @ Q.T
    mids = np.arange(-45, 46, 3) / 60 if not fixed else np.array([0.0])
    shift = x[None, :] - mids[:, None]
    score = []
    for a in scales:
        loss = signal(shift, dt, profile(j, d + a * change, limb, geometry))
        v = loss - (loss @ Q) @ Q.T
        gain = np.maximum(-(r @ v.T), 0) ** 2 / (v * v).sum(axis=1)
        score.append(gain.max(axis=1))
    return np.array(score).T


def implant(x, dt, e, changed, n, rng):
    # Separate stellar-disc quadrature in planet-centered Cartesian coordinates.
    # Quadratic limb coefficients and depth vary across realizations.
    j, d, change, _ = spec(e)
    dur = d + changed * change + rng.normal(0, 0.055, n)
    mid = rng.uniform(-0.18, 0.18, n)
    k = K[j] * rng.uniform(0.96, 1.04, n)
    b0, t0 = BASE[j]
    b = np.sqrt(
        np.maximum(0, (1 + k) ** 2 - ((1 + k) ** 2 - b0**2) * (dur / t0) ** 2)
    ) + rng.normal(0, 0.008, n)
    u, v = rng.uniform(0.18, 0.38, n), rng.uniform(0.15, 0.32, n)
    scale = rng.uniform(0.75, 1.10, n)
    return occultation(x, dt, mid, k, b, u, v, scale, dur)


def occultation(x, dt, mid, k, b, u, v, scale, dur):
    grid = np.linspace(0, 1, 181)
    a, w = np.polynomial.legendre.leggauss(20)
    # Slice the planet in strips parallel to the local stellar limb, integrating
    # the quadratic law analytically along each strip.
    z = np.sqrt(b[:, None] ** 2 + (((1 + k) ** 2 - b * b)[:, None]) * grid**2)
    L = z - k[:, None]
    H = np.minimum(1, z + k[:, None])
    r = ((H + L)[:, :, None] + (H - L)[:, :, None] * a) / 2
    yy = np.sqrt(np.maximum(0, 1 - r * r))
    h = np.minimum(
        yy, np.sqrt(np.maximum(0, k[:, None, None] ** 2 - (r - z[:, :, None]) ** 2))
    )
    t = np.sqrt(np.maximum(0, yy**2 - h**2))
    f0 = 2 * h
    f1 = h * t + yy**2 * np.arcsin(np.clip(h / np.maximum(yy, 1.0e-12), 0, 1))
    f2 = 2 * h * (yy**2 - h * h / 3)
    f = (
        (1 - u - v)[:, None, None] * f0
        + (u + 2 * v)[:, None, None] * f1
        - v[:, None, None] * f2
    )
    loss = (f @ w) * (H - L) / 2 * (scale * 1000 / np.pi / (1 - u / 3 - v / 6))[:, None]
    # Independent box integration by sub-sampling.
    return np.array(
        [
            np.interp(
                abs(x[:, None] - m + dt * ((np.arange(13) + 0.5) / 13 - 0.5)),
                grid * D / 2,
                y,
                right=0,
            ).mean(1)
            for m, D, y in zip(mid, dur, loss)
        ]
    )


def controls(t, y, dt, blank, e, d, n=384):
    from tess import eligible

    rng = np.random.default_rng(91200 + e)
    # Resample whole windows. The centers and realizations are not independent trials.
    pools = []
    nh = int(round(9 / dt))
    x = np.arange(-nh, nh) * dt
    for i in range(nh, len(t) - nh, max(1, int(round(2 / dt)))):
        if not blank[i]:
            continue
        time = 24 * (t[i - nh : i + nh] - t[i])
        ok = blank[i - nh : i + nh]
        if not np.all(ok) or np.max(abs(time - x)) > 0.2 * dt:
            continue
        pools.append(y[i - nh : i + nh])
    a = np.array(pools)
    if len(a) < 8:
        # Interrupted campaigns: common coarse grid, using shared valid blocks.
        return gaps(t, y, dt, blank, e, d, n, rng)
    return block(e, x, a, dt, n, rng)


def block(e, x, a, dt, n, rng):
    w = np.median(abs(np.diff(a, axis=1))) / 0.954
    bins = rng.integers(0, len(a), n)
    out = []
    for state in (-1, 0, 1):
        y = a[bins] if state < 0 else a[bins] - implant(x, dt, e, state, n, rng)
        out.append(scores(x, y, dt, e, [0, 1]) / w**2)
    return np.array(out), w, len(a)


def gaps(t, y, dt, blank, e, d, n, rng):
    from tess import eligible

    out = []
    for t0 in t[:: max(1, int(round(2 / dt)))]:
        x = 24 * (t - t0)
        k = abs(x) < 9
        if not blank[k].all() or not eligible(x, dt, d):
            continue
        out.append((x[k], y[k]))
    assert len(out) >= 8
    w = np.median(abs(np.diff(y[blank]))) / 0.954
    choices = rng.integers(0, len(out), n)
    results = np.zeros((3, n, 2))
    for i, (x, z) in enumerate(out):
        m = choices == i
        if m.any():
            for state in (-1, 0, 1):
                v = z if state < 0 else z - implant(x, dt, e, state, m.sum(), rng)
                results[state + 1, m] = scores(x, v, dt, e, [0, 1]) / w**2
    return results, w, len(out)
