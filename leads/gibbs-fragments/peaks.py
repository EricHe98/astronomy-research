"""Find compact sources in a co-moving field before assigning identities."""

import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.optimize import least_squares

STEP = 0.04
N = 310
Y, X = np.mgrid[-N : N + 1, -N : N + 1]
R = np.hypot(X, Y) * STEP
FIELD = (R > 2) & (R < 10)
PREFIX = ["2015", "2018", "may", "july"]


def pack(names):
    out = {}
    log = {}
    for key in names:
        with np.load(Path("../../data/cache") / (key + "-stack.npz")) as z:
            a = np.concatenate([z["full"][None], z["orbits"]])
            v = np.arcsinh(a / 0.025) * 175
            assert np.nanmax(abs(v)) < 32767
            out[key] = np.where(np.isfinite(v), np.rint(v), -32768).astype("<i2")
            log[key] = json.loads(str(z["info"]))
    np.savez_compressed("field.npz", **out)
    Path("frames.json").write_text(
        json.dumps(log, indent=1, allow_nan=False) + "\n", encoding="utf8", newline="\n"
    )


def load(k):
    with np.load("field.npz") as f:
        a = f[k]
    return 0.025 * np.sinh(np.where(a == -32768, np.nan, a / 175.0))


def smooth(a, s):
    w = gaussian_filter(np.isfinite(a).astype(float), s)
    return gaussian_filter(np.nan_to_num(a), s) / np.maximum(0.001, w), w


def bandpass(a, coverage=0.65):
    core, w = smooth(a, 1.05)
    broad, _ = smooth(a, 6)
    return np.where(w > coverage, core - broad, np.nan)


def noise(a):
    b = bandpass(a)
    return 1.4826 * np.nanmedian(abs(b[FIELD]))


def gaussian(a, xi, yi, sigma=1.05):
    # Fit a symmetric PSF over a tilted sky. Peak detection uses a separate filter.
    n = 5
    y, x = np.mgrid[-n : n + 1, -n : n + 1]
    p = a[yi - n : yi + n + 1, xi - n : xi + n + 1]
    good = np.isfinite(p)
    if good.sum() < 60:
        return np.full(4, np.nan)
    mat = np.stack([np.ones_like(x), x, y], -1)[good]
    x = x[good]
    y = y[good]
    z = p[good]

    def fit(q):
        f = np.exp(-0.5 * ((x - q[0]) ** 2 + (y - q[1]) ** 2) / sigma**2)
        d = np.column_stack([f, mat])
        b = np.linalg.lstsq(d, z, rcond=None)[0]
        return d @ b - z, b[0]

    q = least_squares(lambda v: fit(v)[0], [0, 0], bounds=(-2, 2), ftol=1e-7, xtol=1e-7)
    if not q.success:
        return np.full(4, np.nan)
    return np.r_[q.x, fit(q.x)[1], np.sqrt(np.mean(fit(q.x)[0] ** 2))]


def candidates(s, mask):
    a = np.nan_to_num(s[0], nan=-100)
    y, x = np.where((a == maximum_filter(a, 7)) & (a >= 4.5) & mask)
    count = np.sum(s[1:, y, x] >= 2.5, axis=0)
    order = np.argsort(-a[y, x])
    return x[order], y[order], count[order]


def search(images, outer=10):
    scores = np.array(
        [bandpass(a, 0.92 if j == 0 else 0.65) / noise(a) for j, a in enumerate(images)]
    )
    x, y, count = candidates(scores, (R > 2) & (R < outer))
    rows = []
    for i, j, c in zip(x, y, count):
        dx, dy, amp, rms = gaussian(images[0], i, j)
        rows.append(
            np.r_[
                -(i + dx - N) * STEP,
                (j + dy - N) * STEP,
                scores[0, j, i],
                c,
                amp,
                rms,
                i,
                j,
                scores[1:, j, i],
            ]
        )
    return np.array(rows).reshape(-1, 7 + len(images))


def accept(row):
    return row[2] >= 5 and row[3] >= 2 and np.isfinite(row[:6]).all() and row[4] > 0


def find(rows, where, radius=0.18):
    return [r for r in rows if np.linalg.norm(r[:2] - where) < radius and accept(r)]


def sample(images, row):
    i, j = map(int, row[6:8])
    estimates = []
    for a in images:
        dx, dy, amp, rms = gaussian(a, i, j)
        estimates.append([-(i + dx - N) * STEP, (j + dy - N) * STEP, amp, rms])
    return np.array(estimates)


def spin(v, k):
    c, s = np.cos(np.deg2rad(k)), np.sin(np.deg2rad(k))
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])


def trials(images, center, delta, fraction, steps=72, ratios=(0.00724, 0.00855)):
    """Place scaled copies of real primary PSFs at rotated sky positions.
    Use the empirical spread of recovered displacements, including blends.
    Recompute the detection statistics in each neighborhood with the global noise.
    """
    sig = np.array([noise(a) for a in images])
    y, x = np.mgrid[-10:11, -10:11]
    core = images[:, N - 10 : N + 11, N - 10 : N + 11]
    psf = np.where(x * x + y * y < 72, np.nan_to_num(core), 0.0)
    results = []
    for idx in range(1, steps):
        pos = np.array([spin(p, 360 * idx / steps) for p in (center, center + delta)])
        pix = pos * np.array([-1, 1]) / STEP + N
        # Count incomplete support as a miss, not a recovered pair.
        mid = np.rint(pix.mean(0)).astype(int)
        radius = 24 + int(np.ceil(np.linalg.norm(delta) / STEP / 2))
        j, i = np.mgrid[-radius : radius + 1, -radius : radius + 1]
        u, v = i + mid[0], j + mid[1]
        good = (u >= 0) & (u < 2 * N + 1) & (v >= 0) & (v < 2 * N + 1)
        a = np.full((len(images), *i.shape), np.nan)
        a[:, good] = images[:, v[good], u[good]]
        for loc, ratio in zip(pix, ratios, strict=True):
            xx, yy = loc
            # Only interpolate a compact empirical template, not the noisy field.
            support = (abs(u - xx) <= 9) & (abs(v - yy) <= 9)
            for plane, p in zip(a, psf):
                plane[support] += (
                    fraction
                    * ratio
                    * map_coordinates(
                        p, [10 + v[support] - yy, 10 + u[support] - xx], order=3
                    )
                )
        scores = np.array(
            [bandpass(f, 0.92 if n == 0 else 0.65) / sig[n] for n, f in enumerate(a)]
        )
        xi, yi, n = candidates(scores, (abs(i) < radius - 8) & (abs(j) < radius - 8))
        valid = (n >= 2) & (scores[0, yi, xi] >= 5)
        xy = np.column_stack([xi, yi])[valid]
        det = []
        for loc in pix:
            d = np.linalg.norm(xy + mid - radius - loc, axis=1)
            if len(d) == 0 or min(d) > 3:
                break
            sx, sy = xy[d.argmin()]
            dx, dy, amp, _ = gaussian(a[0], sx, sy)
            if not (amp > 0 and np.hypot(dx, dy) < 2.8):
                break
            det.append(np.array([sx + dx, sy + dy]) + mid - radius - loc)
        if len(det) == 2:
            results.append((det[1] - det[0]) * STEP)
    return np.array(results).reshape(-1, 2)


def associations(rows, b, deltas):
    """Apply the same two-spacecraft-orbit and positional rule at every rotation."""

    def hits(angle):
        at = spin(b, angle)
        options = []
        for x in find(rows, at):
            for j, d in enumerate(deltas):
                for y in find(rows, x[:2] + spin(d, angle), 0.14):
                    options.append((j, x, y))
        return options

    matches = hits(0)
    return matches, sum(bool(hits(a)) for a in range(5, 360, 5))


def pair_error(images, b, c):
    # A spacecraft orbit is the repeat unit. Use scatter of individual
    # orbit positions, not the error of their mean, with a 20 mas floor.
    diff = (sample(images, c) - sample(images, b))[:, :2]
    good = np.isfinite(diff[1:]).all(axis=1)
    assert good.sum() >= 2
    return diff[0], np.maximum(np.std(diff[1:][good], axis=0, ddof=1), 0.020), diff[1:]
