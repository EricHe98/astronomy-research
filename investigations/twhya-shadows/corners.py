"""Fixed reductions for the held-aside STIS BAR10 corners. Detector units are pixels."""

from stis import median as med
from measure import combine
from compare import harmonic
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

Y, X = np.mgrid[-50:50, -75:76]
PA = np.arange(2.5, 360.0, 5.0)
SECT = np.array([0, 110, 236])
ARC = np.abs((PA[None, :] - SECT[:, None] + 180) % 360 - 180) <= 25


def center(a, c, debug=False):
    # One entire spike half-arm hidden by BAR10. Use only exposed arms.
    arms = []
    for s in [1, -1]:
        coords = []
        for sign in [-1, 1]:
            if s * sign > 0 and (sign > 0) == (c == "LL"):
                continue
            x = sign * np.arange(14, 43)
            y0 = s * x
            v = np.arange(-8, 9)
            strips = a[50 + np.clip(y0[:, None] + v, -50, 49), 75 + x[:, None]]
            b = np.nanargmax(med(strips * abs(x[:, None]), 0))
            t = abs(v - v[b]) <= 3
            bg = med(strips[:, ~t], 1)
            weight = np.maximum(0, strips[:, t] - bg[:, None]) ** 2
            centroid = np.nansum(weight * v[t], 1) / np.maximum(
                np.nansum(weight, 1), 1e-8
            )
            ok = (
                (np.isfinite(weight).sum(1) >= 6)
                & (abs(centroid - v[b]) < 2)
                & (np.nansum(weight, 1) > 0)
            )
            assert ok.sum() >= 10
            coords.append([x[ok], centroid[ok]])
        xi, yi = np.concatenate(coords, axis=1)
        fit = least_squares(
            lambda par: par[0] + par[1] * xi - yi,
            [np.median(yi), 0],
            loss="soft_l1",
            f_scale=0.2,
        )
        assert fit.success
        if debug:
            print(s, len(xi), fit.x, np.std(fit.fun))
        arms.append((fit.x[0], s + fit.x[1]))
    b, m = np.array(arms).T
    xc = (b[1] - b[0]) / (m[0] - m[1])
    return np.array([xc, b[0] + m[0] * xc])


def coords(x, y, theta=0):
    u, v = X - x, Y - y
    return u, v, np.hypot(u, v), (theta + np.degrees(np.arctan2(-u, v))) % 360


def occ(c, margin=0):
    # Lower two corners lie near y=−3, x=−4 (LL) or +4 (LR) relative to nominal origins.
    return (Y < -8 - margin) | ((X if c == "LR" else -X) > 9 + margin)


def shift(a, dx, dy):
    return map_coordinates(a, [Y + 50 + dy, X + 75 + dx], order=1, cval=np.nan)


def spikes(a, c, xy):
    x0, y0 = xy
    levels = []
    for s in [-1, 1]:
        for sign in [-1, 1]:
            if s * sign > 0 and (sign > 0) == (c == "LL"):
                continue
            x = sign * np.arange(20, 39)
            p = np.arange(-9, 10)
            y = np.round(s * (x - x0) + y0 - 0.007 * x).astype(int)
            strips = a[50 + y[:, None] + p, 75 + x[:, None]]
            bg = med(strips[:, abs(p) > 5], 1)
            core = strips[:, abs(p) <= 5]
            ok = np.isfinite(core).all(1) & np.isfinite(bg)
            vals = (np.sum(core[ok], axis=1) - bg[ok] * 11) * 2 * x[ok] ** 2
            assert len(vals) >= 3, len(vals)
            levels.append(np.median(vals))
    return np.array(levels)


def calib(a, ref, c):
    xy = center(a, c)
    xy0 = center(ref, c)
    s = spikes(a, c, xy) / spikes(ref, c, xy0)
    return np.r_[xy, xy0 - xy, np.median(s), s]


def annulus(a, ref, c, p, theta, dk=0.0, sx=0.0, sy=0.0, w=0.0, radius=88):
    x, y, dx, dy, k = p[:5]
    u, v, r, pa = coords(x, y, theta)
    idx = np.floor(pa / 5).astype(int) % 72
    # Bilinear interpolation. Any bad value in a 2x2 stencil yields NaN.
    pred = shift(ref, dx + sx, dy + sy)
    mask = (
        occ(c, w)
        & (abs(abs(u) - abs(v)) > 4.6 + w)
        & (abs(r - radius / 60.14 / 0.05077) < 2.5)
    )
    good = mask & np.isfinite(a) & np.isfinite(pred)
    ix = idx[good]
    f = (a[good] - k * (1 + dk) * pred[good]) * r[good] ** 2
    return np.array(
        [
            np.median(f[ix == i]) if n >= 4 else np.nan
            for i, n in enumerate(np.bincount(ix, minlength=72))
        ]
    )


def score(prof):
    common = np.isfinite(prof).all(0)
    n = (ARC & common).sum(1)
    sec = np.array([[med(p[at & common]) for at in ARC] for p in prof])
    q = np.log((sec[1, 2] / sec[1, 0]) / (sec[0, 2] / sec[0, 0]))
    d = sec[:, 1:].mean(1) - sec[:, 0]
    return n, sec, q, d


YEARS = [2023, 2024]
SETS = dict(all=[0, 1, 2, 3], LL=[0, 1], LR=[2, 3], roll1=[0, 2], roll2=[1, 3])
ARMS = [("LL", "roll1"), ("LL", "roll2"), ("LR", "roll1"), ("LR", "roll2")]
FAKES = {2023: [-37.1231, -22.1231], 2024: [-47.4438, -17.4438]}


def inject(a, c, theta, model, scale=0.05, brightness=365):
    # Synthesize static rings in the existing PSF, including real bad-pixel masks.
    _, _, r, pa = coords(*center(a, c), theta)
    disk = np.interp(pa, PA, model, period=360)
    return a * scale + disk * brightness / np.maximum(r, 10) ** 2


def prepare(d, other=False, fake=None, scale=0.05):
    frames = {}
    for y in YEARS:
        frames[y] = []
        for j, (c, kind) in enumerate(ARMS):
            ref = d[4047 - y if other else y, c, "ref"]["a"]
            if fake is None:
                a = d[y, c, kind]["a"]
                theta = d[y, c, kind]["pa"]
            else:
                theta = FAKES[y][j % 2]
                a = inject(d[y, c, "ref"]["a"], c, theta, fake, scale)
            p = calib(a, ref, c)
            frames[y].append((a, ref, c, p, theta))
    return frames


def curves(frames, **opt):
    return np.array([[annulus(*item, **opt) for item in frames[y]] for y in YEARS])


def pair(p, key="all"):
    return np.stack([combine(q[SETS[key]]) for q in p])


def check(snapshot):
    from measure import load

    old, images = load()
    d = {
        (row["year"], row["corner"], row["kind"]): dict(row, a=images[row["id"]])
        for row in old
        if "corner" in row
    }
    assert len(d) == 12
    opts = [
        {},
        dict(sx=-0.15),
        dict(sx=0.15),
        dict(sy=-0.15),
        dict(sy=0.15),
        dict(dk=-0.07),
        dict(dk=0.07),
    ]
    for other in [False, True]:
        f = prepare(d, other)
        a = [curves(f, **opt) for opt in opts]
        for name in SETS:
            p = pair(a[0], name)
            n, sec, q, delta = score(p)
            print(
                "BAR10 swapped",
                other,
                name,
                "coverage, N/E/SW, log change, D, harmonic",
                n,
                sec,
                q,
                delta,
                harmonic(p[1]),
            )
            if name == "LR":
                assert n[0] == 0 and not np.isfinite(q)
            else:
                assert min(n) >= (5 if name == "all" else 3) and q > 0
        fit = pair(a[0])
        np.testing.assert_allclose(score(fit)[2], 0.321 if other else 0.444, atol=0.002)
        choices = [np.array([x[0], y[1]]) for x in a for y in a] + [curves(f, w=1.5)]
        for name in ["all", "roll1", "roll2", "LL"]:
            q = [score(pair(p, name))[2] for p in choices]
            print("BAR10 nuisance range", name, min(q), max(q))
            if name == "all":
                assert min(q) > 0.16
        # Whole 2016 image pattern rotated in steps, plus a flat ring. Both years
        # receive the same illumination, preserving detector support and PSF artifacts.
        controls = [np.ones(72)] + [np.roll(snapshot, i) for i in range(72)]
        scores = []
        for model in controls:
            p = pair(curves(prepare(d, other, model)))
            count, _, q, _ = score(p)
            assert min(count) >= 5
            scores.append(q)
        print("BAR10 static insertions", len(scores), min(scores), max(scores))
        assert max(abs(np.array(scores))) < 0.16
