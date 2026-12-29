"""Dust ridges in sky polar coordinates. Degrees east of north and arcseconds."""

import numpy as np
from scipy.ndimage import gaussian_filter1d, map_coordinates

ANGLE = np.linspace(200, 240, 201)
RADIUS = np.linspace(4.5, 45.5, 821)
USE = (ANGLE >= 205) & (ANGLE <= 235)
SHELLS = np.arange(3, 17)
MAIN = (SHELLS >= 4) & (SHELLS <= 10)
BANDS = ("f770w", "f1500w", "f2100w")


def data(z, band):
    x = z[band + "_map"]
    return (
        np.where(x == -32768, np.nan, np.sinh(x / 2000.0) * 0.05),
        z[band + "_meta"],
        z[band + "_field"],
    )


def path(z, step=0.0):
    """Trace shells in just the supplied epoch. Step sets the radial search centers."""
    cube, _meta, _stars = data(z, BANDS[0])
    y = cube[0]
    hp = gaussian_filter1d(y - gaussian_filter1d(y, 13, axis=0), 6, axis=1)
    traces = []
    for j in SHELLS:
        c0 = 1.74 + (j - 1) * 2.67 + step
        win = np.flatnonzero(abs(RADIUS - c0) < 0.40 * 2.67)
        peak = RADIUS[win[hp[win].argmax(axis=0)]]
        use = (ANGLE >= 211) & (ANGLE <= 232)
        # Iterate Huber-like weights to suppress contaminating sources.
        curve = peak.copy()
        for i in range(5):
            w = (
                1
                if i == 0
                else np.minimum(1, 0.11 / np.maximum(0.001, abs(peak - curve)))
            )
            curve = np.polyval(
                np.polyfit(
                    ANGLE[use] - 220,
                    peak[use],
                    3,
                    w=np.broadcast_to(w, peak.shape)[use],
                ),
                ANGLE - 220,
            )
        traces.append(np.clip(curve, c0 - 0.40 * 2.67, c0 + 0.40 * 2.67))
    return np.array(traces)


def masks(trace, meta, stars, j, opp=False, extra=0):
    theta = ANGLE - 180 * opp
    # Three main directions (and the secondary-strut pair) in each half-turn.
    roll = meta[1]
    spike = np.min(
        abs(
            np.sin(
                np.radians(
                    theta[None, :] - roll - np.array([0.0, 60.0, 120.0, 90.0])[:, None]
                )
            )
        ),
        axis=0,
    )
    ok = trace * spike > ([0.86, 1.12, 1.38][j] + extra)
    phi = np.deg2rad(theta)
    for e, n in stars:
        rad = np.hypot(e, n)
        if rad < 4 or rad > 47:
            continue
        offset = e * np.cos(phi) - n * np.sin(phi)
        along = e * np.sin(phi) + n * np.cos(phi)
        ok &= ~(
            (abs(offset) < [0.49, 0.69, 0.82][j] + extra)
            & (abs(trace - along) < 1.4 + extra)
        )
    return ok


def radial(img, trace, step=0):
    r = (trace + step - RADIUS[0]) / 0.05
    u = np.broadcast_to(np.arange(len(ANGLE)), r.shape)
    return map_coordinates(img, [r, u], order=1, mode="constant", cval=np.nan)


def contrast(img, trace, step=0, width=0.16):
    a = gaussian_filter1d(img, width / 0.05, axis=0)
    return radial(a, trace, step) - 0.5 * (
        radial(a, trace, step - 0.94) + radial(a, trace, step + 0.94)
    )


def smooth(y, ok, sigma):
    v = np.broadcast_to(np.asarray(sigma), len(y))
    ans = []
    for a, m, s in zip(y, ok, v):
        if s < 0.04:
            ans.append(np.where(m, a, 0))
            continue
        den = gaussian_filter1d(m.astype(float), s / 0.2)
        ans.append(
            gaussian_filter1d(np.where(m, a, 0.0), s / 0.2) / np.maximum(0.001, den)
        )
    return np.array(ans)


def fine(bright, ok, trace, j, target=0.82):
    # Bring each shell to an approximately common angular resolution.
    beam = [0.269, 0.49, 0.70][j]
    native = np.degrees(beam / 2.35482 / np.median(trace, axis=1))
    extra = np.sqrt(np.maximum(0, target**2 - native**2))
    y = smooth(bright, ok, extra)
    width = 1.35 * target
    # Double high-pass to cancel curvature in the common C1 envelope.
    local = smooth(y, ok, width)
    wave = y - 2 * local + smooth(local, ok, width)
    amp = np.nanpercentile(np.where(ok & USE, abs(local), np.nan), 90, axis=1)[:, None]
    return np.where(ok, wave / np.maximum(abs(local), 0.32 * amp), np.nan)


def profiles(z, band, trace, step=0, opp=False, target=0.82, extra=0):
    cube, m, stars = data(z, band)
    j = BANDS.index(band)
    bright = contrast(cube[int(opp)], trace, step)
    ok = masks(trace + step, m, stars, j, opp, extra) & np.isfinite(bright)
    return bright, ok, fine(bright, ok, trace + step, j, target)


def match(a, b):
    out = np.empty((len(a), len(b)))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            k = USE & np.isfinite(x + y)
            out[i, j] = (
                np.corrcoef(x[k], y[k])[0, 1] if k.sum() > 0.35 * USE.sum() else np.nan
            )
    return out


def summary(mat):
    same = np.diag(mat)
    off = mat[~np.eye(len(mat), dtype=bool)]
    return np.array(
        [
            same.mean(),
            off.mean(),
            same.mean() - off.mean(),
            (mat.argmax(1) == np.arange(len(mat))).sum(),
        ]
    )


def texture(img):
    """Small features in the sky image before any shell trace is applied."""
    # A fixed polar high pass in *sky angles*. No assumed ridge in this step.
    u = gaussian_filter1d(img, 0.105 / 0.05, axis=0)
    u -= gaussian_filter1d(u, 0.54 / 0.05, axis=0)
    u = gaussian_filter1d(u, 0.49 / 0.2, axis=1)
    return u - gaussian_filter1d(u, 1.4 / 0.2, axis=1)


def patches(img, tr):
    h = texture(img)
    return np.array([radial(h, tr, d) for d in np.linspace(-1.1, 1.5, 53)])


def motion(a, b, tr, m1, m2, remove_profile=False):
    """Competing displacement predictions. No fitted radial rescaling."""
    z1 = patches(a, tr)
    z2 = patches(b, tr)
    idx = np.arange(10, 35)  # -0.60 through +0.60
    grid = np.arange(-8, 19) * 0.05
    corr = []
    for step in range(-8, 19):
        v = z1[idx]
        w = z2[idx + step]
        use = USE & m1 & m2
        ok = use[None, :, :] & np.isfinite(v + w)

        def flat(x, ok=ok):
            tmp = np.where(ok, x, 0)
            if remove_profile:
                avg = tmp.sum(axis=2, keepdims=True) / np.maximum(
                    1, ok.sum(axis=2, keepdims=True)
                )
                return np.where(ok, x - avg, 0)
            return np.where(
                ok,
                x
                - tmp.sum((0, 2))[None, :, None]
                / np.maximum(1, ok.sum((0, 2)))[None, :, None],
                0,
            )

        u, y = map(flat, (v, w))
        corr.append(
            (u * y).sum((0, 2)) / np.sqrt((u * u).sum((0, 2)) * (y * y).sum((0, 2)))
        )
    corr = np.array(corr)
    return grid, corr


def evaluate(mat):
    from itertools import permutations

    n = len(mat)
    assert n >= 5 and np.isfinite(mat).all()
    p = np.asarray(list(permutations(range(n))))
    d = mat[np.arange(n), p].mean(axis=1)
    a = summary(mat)
    drops = []
    for i in range(n):
        keep = np.arange(n) != i
        drops.append(summary(mat[keep][:, keep])[2])
    return np.r_[
        a,
        np.mean(d >= d[0] - 1e-12),
        min(drops),
        max(drops),
        np.mean([mat.diagonal(1), mat.diagonal(-1)]),
    ]


def frozen(z):
    trace = path(z)
    profiles0 = [profiles(z, band, trace) for band in BANDS]
    return {
        "trace": trace,
        "prediction": np.stack([t[2] for t in profiles0]),
        "peak": np.stack([t[0] for t in profiles0]),
        "valid": np.stack([t[1] for t in profiles0]),
    }
