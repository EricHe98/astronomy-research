"""Geometry and differential photometry. East is positive x, north is positive y."""

import warnings

import numpy as np
from scipy.ndimage import gaussian_filter as gf
from scipy.ndimage import map_coordinates

STEP = 0.04
N = 300
yy, xx = np.mgrid[-N : N + 1, -N : N + 1] * STEP
PC = 3530000 / 206265
THETA = np.arange(60.5, 170, 1.0)
ANGLES = THETA.reshape(5, -1).mean(axis=1)
RAD = np.arange(36, 316) * 0.01
EARLY = ["216", "365", "533", "699", "881", "988", "1138", "1296", "1415"]
LATE = ["4073", "4275"]


def encode(a):
    # Precision better than 0.02 units around 100. Reserve the first code for masks.
    z = np.rint(4000 * np.arcsinh(a / 100))
    assert np.nanmax(abs(z)) < 32767
    return np.where(np.isfinite(z), z, -32768).astype(np.int16)


def decode(a):
    return np.where(a == -32768, np.nan, 100 * np.sinh(a / 4000.0))


def smooth(a, s, threshold=0.25):
    ok = np.isfinite(a)
    w = gf(ok.astype(float), s)
    out = gf(np.where(ok, a, 0), s) / np.maximum(w, 1.0e-9)
    return np.where(w > threshold, out, np.nan)


def median(a, axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmedian(a, axis=axis)


def center(a):
    w = xx * xx + yy * yy < 0.55**2
    loc = np.nanargmax(np.where(w, a, -np.inf))
    cx, cy = xx.flat[loc], yy.flat[loc]
    for _ in range(10):
        p = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (0.12**2 * 2)) * np.nan_to_num(
            a - 95.0
        )
        cx = (xx * p).sum() / p.sum()
        cy = (yy * p).sum() / p.sum()
    return cx, cy


def differ(a, b, *, outside=None):
    aa = smooth(a, 1.25)
    bb = smooth(b, 1.25)
    u = (
        (xx * xx + yy * yy > 3.55**2)
        & (xx * xx + yy * yy < 8.9**2)
        & np.isfinite(aa + bb)
    )
    x = np.stack(
        [bb[u], np.ones(u.sum()), xx[u], yy[u], (bb - smooth(bb, 2))[u]], axis=1
    )
    if outside is not None:
        # Place even the comparison arcs outside the photometric fit. Include
        # gradients of the reference to absorb a residual subpixel shift.
        cols = [bb, np.ones_like(bb), xx, yy, bb - smooth(bb, 2), *np.gradient(bb)]
        u = (np.hypot(xx - outside[0], yy - outside[1]) > 11.7) & np.all(
            np.isfinite([aa, *cols]), axis=0
        )
        x = np.column_stack([v[u] for v in cols])
    y = aa[u]
    w = np.ones(len(y))
    for j in range(6):
        par = np.linalg.lstsq(x * w[:, None], y * w, rcond=None)[0]
        w = 1 / np.hypot(1, (x @ par - y) / 3)
    d = (
        aa
        - par[0] * bb
        - par[1]
        - par[2] * xx
        - par[3] * yy
        - par[4] * (bb - smooth(bb, 2))
    )
    if outside is not None:
        d -= par[5] * cols[5] + par[6] * cols[6]
    return d, par


def radius(z, d):
    t = d * 0.3066014 / 365.25
    return (t * t + 2 * z * t) ** 0.5 * 206265 / 3530000


def tau(day):
    return np.array(day) * 0.3066014 / 365.25


def depth(r, d):
    return ((PC * r) ** 2 - tau(d) ** 2) / (2 * tau(d))


def tilted(par, day):
    s = tau(day)
    u = np.deg2rad(ANGLES)
    a = par[0] * np.sin(u) + par[1] * np.cos(u)
    return (a * s + np.sqrt((a * s) ** 2 + s * (s + 2 * par[2]))) / PC


def samples(a, radii, cc, angles=THETA):
    """Same-direction subtraction 180 degrees apart suppresses the supernova halo."""
    t = np.deg2rad(angles)
    x = np.outer(radii, np.sin(t))
    y = np.outer(radii, np.cos(t))
    centers = np.atleast_2d(cc)

    def values(sign):
        return map_coordinates(
            a,
            [
                N + (sign * y + centers[:, 1, None, None]) / STEP,
                N + (sign * x + centers[:, 0, None, None]) / STEP,
            ],
            order=1,
        )

    return values(1), values(-1)


def profiles(d, cc, radii=RAD):
    a, b = samples(d, radii, cc)
    z = (a - b)[0]
    return np.column_stack(
        [
            median(z, 1),
            median(z.reshape(len(z), 5, 22), 2),
            median(a[0], 1),
            median(b[0], 1),
        ]
    )


def peak(rr, p):
    ok = np.isfinite(p)
    assert ok.any()
    k = np.nanargmax(p)
    return np.array([rr[k], p[k]])


def estimate(d, cc, t):
    q = profiles(d, cc)
    best = np.array([peak(RAD, v) for v in q.T[:6]])
    return q, best, depth(best[:, 0], t)


def plane(rows):
    # Independent radius for each of the five sectors. The first visit is PSF dominated.
    t = np.deg2rad(ANGLES)
    a = []
    for day, r in rows:
        a.extend(
            np.c_[r * PC * np.sin(t), r * PC * np.cos(t), np.ones(5), depth(r, day)]
        )
    x = np.array(a)
    return np.linalg.lstsq(x[:, :3], x[:, 3], rcond=None)[0]


def controls(cc):
    # Entire 3.15 arcsec search circle avoids the real echo and stays inside the reference.
    k = np.arange(360)
    angle = k * np.pi * (3 - np.sqrt(5))
    r = np.sqrt(6.55**2 + (8.4**2 - 6.55**2) * (k + 0.5) / len(k))
    return np.c_[r * np.cos(angle), r * np.sin(angle)] + cc


def arcs(d, r, cc, fraction=0.70):
    # Test the primary angular sector and its opposite with identical freedom.
    radii = r + np.arange(-12, 13) * 0.01
    a, b = samples(d, radii, cc)
    both = a - b
    ok = (np.isfinite(both).sum(2) >= fraction * len(THETA)).all(axis=1)
    scores = median(both[ok], 2)
    return radii, both[ok], scores, ok


def threshold(v, q):
    # Strict upper-tail rank, include target in the denominator.
    return (1 + np.sum(v >= q)) / (1 + len(v))


def angular_test(d, cc, r, fraction=0.70):
    radii, signal, score, ok = arcs(d, r, np.vstack([cc, controls(cc)]), fraction)
    if not ok[0]:
        raise ValueError("Insufficient ray coverage")
    i = score[0].argmax()
    sig = median(signal[0, i].reshape(5, 22), 1)
    control = score[1:].max(1)
    val = score[0, i]
    return np.r_[
        radii[i], val, threshold(control, val), len(control), (-score[0]).max(), sig
    ], control


def completeness(d, cc, r, limit, fraction=0.70, offset=0.0):
    radii, noise, _, valid = arcs(d, r, controls(cc), fraction)
    # Place a curved stripe of varying width on the subtracted control fields.
    # Half have gaps. These use no fitted arc and no noise realizations from the SN.
    k = np.arange(len(valid))[valid]
    phase = k[:, None, None] * 2.39996 + np.deg2rad(THETA)[None, None, :] * 4
    shift = 0.045 * np.sin(phase)
    width = np.where((k // 2) % 2, 0.055, 0.095)[:, None, None]
    keep = np.where((k % 2)[:, None, None] == 1, np.cos(phase * 2) > -0.60, True)
    model = keep * np.exp(
        -0.5 * ((radii[None, :, None] - r - offset - shift) / width) ** 2
    )
    out = []
    for amp in [0, 0.5, 1, 2, 4, 8, 16]:
        curves = median(noise + amp * model, 2)
        best = curves.max(1)
        bias = radii[curves.argmax(1)] - r - offset
        for i in [0, 1]:
            part = best[k % 2 == i]
            out.append(
                [
                    amp,
                    i,
                    len(part),
                    np.count_nonzero(part > limit),
                    *np.percentile(bias[k % 2 == i], [16, 50, 84]),
                ]
            )
    return np.array(out)


def full_null(d, cc):
    vals = []
    for u in np.array_split(controls(cc), 18):
        x, y = samples(d, RAD, u)
        v = x - y
        good = (np.isfinite(v).mean(2) > 0.70).all(1)
        vals.extend(median(v[good], 2).max(1))
    return np.array(vals)


def limit(ctrl, p):
    return np.sort(ctrl)[-max(1, int(p * (len(ctrl) + 1)))]


def measurement(d, cc, t, alpha, fraction=0.70):
    result = {}
    for z in [228, 330]:
        r = radius(z, t)
        q, v = angular_test(d, cc, r, fraction)
        result[str(z)] = q
        result["null" + str(z)] = v
        if z == 228:
            result["recover"] = completeness(d, cc, r, limit(v, alpha), fraction)
    result["profiles"], result["peaks"], result["depth"] = estimate(d, cc, t)
    return result


def location(d, cc, r):
    # A larger interval is for sector geometry only, not a second detection test.
    radii = r + np.arange(-32, 33) * 0.01
    p = profiles(d, cc, radii)
    return np.array([peak(radii, q) for q in p.T[:6]])


def differential(second, first, cc, r, fraction=0.70):
    """Compare outer-minus-inner flux in a difference with no 2006 pixels."""
    d, _fit = differ(second, first)
    radii = r + np.arange(-13, 14) * 0.01
    v, w = samples(d, radii, np.vstack([cc, controls(cc)]))
    q = v - w
    ok = (np.isfinite(q).mean(2) >= fraction).all(1)
    if not ok[0]:
        raise ValueError("Insufficient ray coverage")
    curves = median(q[ok], 2)
    outer = curves[:, 17:26].mean(1)
    inner = curves[:, 1:10].mean(1)
    return outer - inner, curves[0]


def ridge(d, cc, radius):
    """Search the original side alone, with flanking radii as local sky."""
    centers = np.vstack([cc, controls(cc)])
    grid = radius + np.arange(-12, 13) * 0.01
    a, b = samples(d, grid, centers)
    inner = samples(d, grid - 0.25, centers)[0]
    outer = samples(d, grid + 0.25, centers)[0]
    local = a - 0.5 * (inner + outer)
    valid = (np.isfinite(local).sum(2) >= 77).all(1)
    assert valid[0]
    profiles = median(local[valid], 2)
    idx = np.argmax(profiles[0])
    mx = profiles.max(1)
    return np.array(
        [
            grid[idx],
            mx[0],
            sum(mx[1:] >= mx[0]),
            len(mx) - 1,
            median(a[0, idx]),
            median(b[0, idx]),
        ]
    )
