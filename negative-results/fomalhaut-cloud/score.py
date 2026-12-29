"""Frozen point and extended-source tests used on STIS roll stacks."""

import warnings

import numpy as np
from scipy import ndimage as ndi

from stis import TRAIN, A, B, R, S, X, Y, combine, frame, hp, mat, rotate, smooth

STAR = np.array([5.435, -13.235])
SCALES = (1.0, 1.65)


def scatter(a):
    return np.nanmedian(abs(a - np.nanmedian(a))) * 1.4826


def matrix(a, b):
    return np.stack(np.broadcast_arrays(a, b), axis=-1)


def sample(d, xy):
    return ndi.map_coordinates(
        d, np.moveaxis(xy[..., ::-1], -1, 0), order=1, cval=np.nan
    )


def field(v, pos):
    m, d = frame(v)
    rot = mat(m[:, 1].mean())
    x, y = np.rint(R + rot @ pos / S).astype(int)
    j, i = np.mgrid[-7:8, -7:8]
    p = d[j + y, i + x]
    p = p - np.nanmedian(p[np.hypot(i, j) > 5])
    w = np.maximum(np.nan_to_num(p), 0) * (np.hypot(i, j) < 3.6)
    xy = np.array([x + (i * w).sum() / w.sum(), y + (j * w).sum() / w.sum()])
    return S * (rot @ (xy - R)), xy


def stamp():
    j, i = np.mgrid[-6:7, -6:7]
    stars = []
    for v in TRAIN:
        pos, xy = field(v, STAR)
        if np.linalg.norm(pos - STAR) > 0.08:
            continue
        d = frame(v)[1]
        p = sample(d, matrix(i, j) + xy)
        stars.append(p - np.nanmedian(p[np.hypot(i, j) > 5]))
    psf = np.nanmedian(stars, 0)
    psf = np.where(np.hypot(i, j) <= 5, np.maximum(0, psf), 0)
    return psf / psf.sum()


def planted(f, angle, points, psf):
    d = f.copy()
    j, i = np.mgrid[-10:11, -10:11]
    for x, y in R + points @ mat(angle) / S:
        a, b = np.rint([x, y]).astype(int)
        sim = ndi.map_coordinates(psf, [(j + b - y) + 6, (i + a - x) + 6], order=3)
        d[b + j, a + i] += sim
    return d


def reduce(vis, ref, points=None, psf=None, width=4, stat="median", strict=False):
    data = {}
    angles = {}
    for v in sorted(set(vis + ref)):
        m, f = frame(v, strict=strict)
        angles[v] = m[:, 1].mean()
        if points is not None and v in vis:
            f = planted(f, angles[v], points, psf)
        data[v] = hp(f, width)
    out = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for v in vis:
            inds = [k for k in ref if abs(angles[v] - angles[k]) > 1.6]
            a = np.stack([data[k] for k in inds])
            pred = np.nanmedian(a, 0)
            if stat == "clipped":
                pred = np.nanmean(np.where(abs(a - pred) < 0.22, a, np.nan), 0)
            out.append(rotate(data[v] - pred, angles[v], strict=strict))
    return np.stack(out)


def controls():
    # Grid spacing 7 pixels > two trial radii. One trial per center.
    y, x = np.mgrid[-294:295:7, -294:295:7]
    return matrix(x, y)[(np.hypot(x, y) * S >= 11.2) & (np.hypot(x, y) * S <= 14.8)] * S


def trials(stack, points):
    # axis order: centers, widths, statistics
    u = combine(stack)
    count = np.isfinite(stack).sum(0)
    a = R + points / S
    out = []
    j, i = np.mgrid[-24:25, -24:25]
    local = matrix(i, j)[(np.hypot(i, j) >= 7) & (np.hypot(i, j) <= 24)]
    j, i = np.mgrid[-3:4, -3:4]
    grid = matrix(i, j)[np.hypot(i, j) * S <= 0.15]
    for s in SCALES:
        f = smooth(u, s)
        f[count < np.ceil(0.8 * len(stack))] = np.nan
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            z = sample(f, a[:, None] + local)
            med = np.nanmedian(z, axis=1)
            err = np.nanmedian(abs(z - med[:, None]), axis=1) * 1.4826
            values = sample(f, a[:, None] + grid)
            ix = np.argmax(np.nan_to_num(values, nan=-np.inf), axis=1)
            mx = values[np.arange(len(a)), ix]
            frac = np.isfinite(z).mean(axis=1)
            valid = np.isfinite(values).all(1) & (frac >= 0.75)
            out.append(
                np.column_stack([sample(f, a), mx, med, err, grid[ix], frac, valid])
            )
    return np.stack(out, 1)


def norm(rows):
    return (rows[:, :, :2] - rows[:, :, 2, None]) / rows[:, :, 3, None]


def center(stack, src, width=1):
    # Subpixel peak via 2D quadratic interpolation around sampled maximum
    p = R + src / S
    f = smooth(combine(stack), width)
    y, x = np.mgrid[-5:6, -5:6]
    grid = matrix(x, y) + np.rint(p).astype(int)
    z = f[grid[:, :, 1], grid[:, :, 0]]
    i, j = np.unravel_index(
        np.nanargmax(np.where(np.linalg.norm(grid - p, axis=2) * S <= 0.15, z, np.nan)),
        z.shape,
    )
    x, y = grid[i, j]
    a = f[y - 1 : y + 2, x - 1 : x + 2]
    d = (
        0.5
        * np.array([a[1, 0] - a[1, 2], a[0, 1] - a[2, 1]])
        / np.array([a[1, 0] - 2 * a[1, 1] + a[1, 2], a[0, 1] - 2 * a[1, 1] + a[2, 1]])
    )
    return (np.array([x, y]) + np.clip(d, -0.5, 0.5) - R) * S


def evaluate(st, src):
    ctl = controls()
    ctl = ctl[np.linalg.norm(ctl - src, axis=1) > 0.36]
    a = trials(st, np.vstack([src, ctl]))
    row = a[0]
    null = a[1:][a[1:, :, -1].all(axis=1)]
    fixed = norm(null)[:, 0, 0]
    maximum = norm(null)[:, :, 1].max(axis=1)
    test = norm(a[:1])[0]
    print(
        len(st),
        center(st, src).round(4),
        row.round(4),
        test.round(2),
        "extreme",
        int((fixed >= test[0, 0]).sum()),
        int((maximum >= test[:, 1].max()).sum()),
        len(null),
        "p99",
        np.percentile(maximum, 99).round(3) if len(null) else None,
        flush=True,
    )
    return a


def sites():
    # Implant lattice on clear side, avoiding the test position. Nearest spacing > 20 pixels.
    rad = np.array([11.5, 12.8, 14.1])[:, None]
    pa = np.deg2rad(np.arange(289, 371, 6))[None, :]
    a = matrix(rad * np.sin(pa), rad * np.cos(pa)).reshape(-1, 2)
    return a[np.linalg.norm(a - A, axis=1) > 0.75]


PRED = np.array([-9.611, 8.627])
ODD = [37, 39, 41]
EVEN = [38, 40, 42]


def calibrate():
    d = reduce(TRAIN, TRAIN)
    print("2023 rank among local maxima, 11 to 15 arcsec")
    w = np.isfinite(d).sum(0)
    a = smooth(combine(d))
    r = S * np.hypot(X, Y)
    f = np.where((w >= 11) & (r > 11) & (r < 15) & np.isfinite(a), a, -np.inf)
    peaks = np.argwhere((f == ndi.maximum_filter(f, 7)) & (f > 0))
    loc = peaks[np.argsort(-f[tuple(peaks.T)])][:3]
    print((loc[:, ::-1] - R) * S)
    assert np.min(np.linalg.norm((loc[:, ::-1] - R) * S - A, axis=1)) < 0.10
    a = evaluate(d, A)
    assert norm(a)[0, 0, 0] > 5
    scores = [norm(trials(g, A[None]))[0, 0, 0] for g in np.split(d, 3)]
    print("blocks", scores)
    assert sum(z > 0 for z in scores) >= 2
    print("field star", np.std([field(v, STAR)[0] for v in TRAIN], 0))
    print("2024 diagnostic")
    evaluate(reduce([33], TRAIN), B)
    print("injection calibration")
    for width in [0, 1.3]:
        sim = reduce(TRAIN, TRAIN, sites(), ndi.gaussian_filter(stamp(), width) * 0.84)
        b = trials(sim, sites())
        raw = trials(d, sites())
        ok = b[:, :, -1].all(1) & raw[:, :, -1].all(1)
        print(
            width,
            len(b),
            ok.sum(),
            (norm(b)[ok, 0, 0] >= 4).sum(),
            np.median((b - raw)[ok, 0, 0]),
            flush=True,
        )


if __name__ == "__main__":
    import sys

    mode = sys.argv[1]
    if mode == "train":
        calibrate()
    else:
        vis = {"first": ODD, "repeat": EVEN, "all": ODD + EVEN}[mode]
        evaluate(reduce(vis, TRAIN), PRED)
