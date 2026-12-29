"""Post-forecast sensitivity and matched-cadence trials. No raw-file dependencies."""

import numpy as np
from scipy.special import j0, j1

from archive import DAY0
from hubble import SCALE, groups, growth, project, weights
from model import RADII, loss, mixture, points, rings, rotate_data
from scans import TRAIN, K, unit


def sample(d):
    m = d["main"]
    day = d["day"][m]
    return m, day, d["age"][m], weights(day)


def powerlaw(q, age, day):
    # Each row in the loss cube is a whole observing group. The grid spans
    # the static solution and leaves the normalization at Hubble free.
    group = groups(day)
    n = group[-1] + 1
    c = np.arange(70, 161) / 100
    slope = np.arange(-10, 81) / 50
    scale = c[None, :, None] * age[:, None, None] ** slope[None, None, :]
    cube = np.array(
        [
            np.interp(x, SCALE, l, left=1, right=1)
            for x, l in zip(scale, loss(q), strict=True)
        ]
    )
    scores = np.array([cube[group == i].mean(0) for i in range(n)])

    def arg(v):
        i, j = np.unravel_index(v.argmin(), v.shape)
        return c[i], slope[j], v[i, j]

    base = arg(scores.mean(0))
    rng = np.random.default_rng(1304)
    trials = rng.multinomial(n, np.ones(n) / n, 1024)
    fits = trials @ scores.reshape(n, -1)
    boot = slope[fits.argmin(1) % len(slope)]
    print(
        "C, exponent, loss",
        np.round(base, 5),
        "group bootstrap 5/50/95",
        np.percentile(boot, [5, 50, 95]),
    )
    year = np.floor((day - 57023) / 365.25).astype(int)
    for y in np.unique(year):
        ok = year != y
        print(
            "omit",
            2015 + y,
            np.round(arg(np.einsum("i,ijk->jk", weights(day[ok]), cube[ok])), 4),
            "forecast gain",
            round(growth(q[ok], age[ok], weights(day[ok]))[-1], 5),
        )
    return np.array(base)


def response_match(d, ctrl, stars, color, extra=None):
    """Retrospective response by CCD row, FoV and pooled window type.

    Take one nearest-flux crossing from each distinct standard. Then combine
    the closest three stars in flux and BP−RP (ties stable). Do not use the
    extension statistic or Hubble-fit quality in selecting standards.
    """
    train = ctrl["valid"] & np.isin(ctrl["id"] % 8, TRAIN)
    bp = stars[:, 3]
    if extra is not None:
        from scans import decode

        more, add_bp = extra
        other = decode(more)
        other["id"] = other["id"] + len(bp)
        bp = np.r_[bp, add_bp]
        ctrl = {k: np.concatenate([ctrl[k], val]) for k, val in other.items()}
        train = np.r_[train, other["reason"] == 0]
    ids = ctrl["id"].astype(int)
    lsf = d["lsf"].copy()
    diagnostics = []
    for i in np.flatnonzero(d["main"]):
        cell = (train & (ctrl["fov"] == d["fov"][i])
                & (np.maximum(ctrl["cl"], 1) == max(d["cl"][i], 1)))
        same = cell & (ctrl["row"] == d["row"][i])
        dist = abs(2.5*np.log10(ctrl["flux"][same] / d["flux"][i]))
        j = np.flatnonzero(same)
        order = np.argsort(dist, kind="stable")
        _, ix = np.unique(ids[j[order]], return_index=True)
        near = j[order[ix]]
        assert len(near) >= 3
        dm = 2.5*np.log10(ctrl["flux"][near] / d["flux"][i])
        dc = bp[ids[near]] - color[i]
        # Equal distance per 0.5 mag in each coordinate. No color penalty
        # if the contemporaneous measurement is absent.
        cost = dm**2 + np.nan_to_num(dc)**2
        sel = np.argsort(cost, kind="stable")[:3]
        v = ctrl["v"][near[sel]]
        lsf[i] = unit(np.median(v.real, axis=0) + 1j*np.median(v.imag, axis=0))
        diagnostics.append([len(np.unique(ids[cell])), len(near), np.min(abs(dc)),
                            np.median(abs(dc[sel])), np.median(abs(dm[sel]))])
    return dict(d, lsf=lsf), np.array(diagnostics)


def aperture_edge(d, stack, edge=450.):
    """Crop the deformed WFC3 template at a conservative AL half-window.

    Recompute the template response for every trial size, so the fitted
    static rival is subjected to exactly the same crop as the forecast.
    """
    from hubble import X, Y

    ok = np.hypot(X, Y) <= 12
    z = stack[:, ok].astype(float)
    z /= z.sum(1, keepdims=True)
    m = d["main"]
    profiles = []
    for angle, length in zip(d["pa"][m], d["len"][m], strict=True):
        phi = np.deg2rad(angle)
        sky = 39.62*(Y[ok]*np.cos(phi) - X[ok]*np.sin(phi))
        origin = z @ sky
        # The WFC3 PSF is removed at the spatial frequency corresponding
        # to the dilated image. Keep its calibration stars unchanged.
        u = SCALE[:, None] * K / length
        phase = np.exp(2j*np.pi*sky[:, None]*u.ravel())
        stars = (z[1:] @ phase) * np.exp(-2j*np.pi*origin[1:, None]*u.ravel())
        psf = (np.maximum(np.median(stars.real, 0), .1)
               + 1j*np.median(stars.imag, 0))
        pos = (sky - origin[0])[:, None] * SCALE
        keep = abs(pos) < edge
        g = z[0] * keep.T
        g /= g.sum(1, keepdims=True)
        # The centroid is a fitted shift. Remove its fractional origin
        # before projecting the retained flux onto the five harmonics.
        y = np.einsum("ij,jik->ik", g, phase.reshape(len(sky), len(SCALE), -1))
        y *= np.exp(-2j*np.pi*origin[0]*u)
        profiles.append(y / psf.reshape(u.shape))
    p = d["lsf"][m]
    return mixture(d["v"][m], p, p[:, None, :] * np.asarray(profiles))[0]


def response_check(ctrl, stars):
    u = ctrl["valid"] & ~np.isin(ctrl["id"] % 8, TRAIN)
    v = ctrl["v"][u]
    p = ctrl["lsf"][u]
    e = np.sqrt(points(v, p))
    # Equivalent signed extra Gaussian sigma from relative harmonic moduli.
    x = (2 * np.pi * K / ctrl["len"][u, None]) ** 2
    x -= x.mean(1, keepdims=True)
    var = -2 * np.sum(x * np.log(abs(v / p)), 1) / np.sum(x * x, 1)
    s = np.sign(var) * np.sqrt(abs(var))
    print("PSF signed width 1/99%, mas", np.percentile(s, [1, 99]))
    for label, g in [
        ("star", ctrl["id"][u]),
        ("CCD row", ctrl["row"][u]),
        ("year", np.floor((ctrl["day"][u] - 57023) / 365.25)),
        ("color half", stars[ctrl["id"][u].astype(int), 3] < np.median(stars[:, 3])),
    ]:
        z = [np.median(e[g == i]) for i in np.unique(g)]
        print(label, "median mismatch extrema", round(min(z), 4), round(max(z), 4))
    return len(e), sum(e > 0.10)


def shifted(d, m, extra):
    # Positive = blur, negative = narrower Gaussian. Include both point and shell.
    x = 2 * np.pi * K / d["len"][m, None]
    return unit(d["lsf"][m] * np.exp(-0.5 * x * x * extra * abs(extra)))


def vary(d, stack):
    m, _day, t, w = sample(d)
    p = d["lsf"][m]
    v = d["v"][m]
    fits = []
    for kwargs, width in [
        ({}, 0),
        ({"aperture": 10}, 0),
        ({"aperture": 14}, 0),
        ({}, -20),
        ({}, 20),
        ({"psf": False}, 0),
        ({"rotate": 90}, 0),
        ({"rotate": 180}, 0),
    ]:
        if not width:
            h = project(d, m, stack, **kwargs)
            if not kwargs:
                baseline = h
            point = p
        else:
            point = shifted(d, m, width)
            h = baseline
        q = mixture(v, point, point[:, None, :] * h)[0]
        g = growth(q, t, w)
        print(kwargs, width, "static/linear/gain", g[2:].round(5))
        fits.append(SCALE[q.argmin(1)])
    return np.array(fits)


def alternatives(key, d):
    m, day, _t, w = sample(d)
    p = d["lsf"][m]
    v = d["v"][m]
    x = 2 * np.pi * K / d["len"][m, None, None]
    sigma = np.arange(5, 401, 5)
    q = mixture(v, p, p[:, None, :] * np.exp(-0.5 * (x * sigma[:, None]) ** 2))[0]
    print("Gaussian + free point, widths free by scan", w @ loss(q.min(1)))
    if key == "del":
        # Schaefer et al. core and outer diameter rates carried forward intact.
        r = (day - DAY0[key]) * 0.156 / 2
        a = x * r[:, None, None]
        for label, f in [("disk", 2 * j1(a) / a), ("ring", j0(1.73 * a))]:
            print(
                "early",
                label,
                "+ point",
                w @ loss(mixture(v, p, p[:, None, :] * f)[0][:, 0]),
            )
        sky = unit(
            p[:, None, :] * np.concatenate([2 * j1(a) / a, j0(1.73 * a)], axis=1)
        )
        print(
            "both early layers + point",
            w @ loss(next(three_rays(unit(v), unit(p), sky, [0], [1]))),
        )


def matched(d, ctrl, h, other):
    """Inject a different line image through held-out empirical Gaia responses.

    Preserve dates and angles. Resample PSFs among the nearest 20 usable
    field crossings in date at matched class and FoV. Fit every simulated
    crossing on the original dilation grid and re-optimize the static size.
    """
    m, _day, t, w = sample(d)
    p = d["lsf"][m]
    held = ctrl["valid"] & ~np.isin(ctrl["id"] % 8, TRAIN)
    pool = []
    for i in np.flatnonzero(m):
        ok = held & (ctrl["cl"] == d["cl"][i]) & (ctrl["fov"] == d["fov"][i])
        j = np.flatnonzero(ok)
        assert len(j) >= 20
        pool.append(j[np.argsort(abs(ctrl["day"][j] - d["day"][i]))[:20]])
    rng = np.random.default_rng(8731)
    out = []
    age = (t - t.min()) / np.ptp(t)
    for trial in range(32):
        star = ctrl["v"][np.array(pool)[np.arange(len(t)), rng.integers(0, 20, len(t))]]
        noise = 0.006 * (rng.normal(size=p.shape) + 1j * rng.normal(size=p.shape))
        frac = np.clip(
            0.55 + (-1) ** trial * 0.60 * (age - 0.5) + rng.normal(0, 0.06, len(t)),
            0.16,
            0.94,
        )[:, None]
        gains = []
        for s in (np.full_like(t, [0.85, 1, 1.20, 1.40][(trial // 2) % 4]), t):
            b = other[np.arange(len(t)), np.rint(100 * s).astype(int) - 25]
            v = star * ((1 - frac) + frac * b) + noise
            q = mixture(v, p, p[:, None, :] * h)[0]
            gains.append(growth(q, t, w)[-1])
        out.append(gains)
    a = np.array(out)
    cut = max(0, np.percentile(a[:, 0], 95))
    print(
        "matched stationary and growing gains, N",
        len(a),
        np.percentile(a, [0, 50, 95, 100], axis=0).round(5),
        "pass",
        (a > cut).sum(0),
    )
    return a


def three_rays(v, p, sky, a, b):
    """Profile three nonnegative flux coefficients over the same position grid."""
    single = mixture(v, p, sky)[0]
    y = rotate_data(v)
    for j, k in zip(a, b, strict=True):
        z = np.stack((p, sky[:, j], sky[:, k]), axis=1)
        mat = (z @ z.conj().swapaxes(1, 2)).real
        prod = (z @ y.conj().swapaxes(1, 2)).real
        full = np.linalg.solve(mat, prod)
        gain = np.max(
            np.where(np.all(full >= 0, axis=1), (full * prod).sum(1), 0), axis=1
        )
        pair = mixture(v, sky[:, j], sky[:, k, None, :])[0][:, 0]
        yield np.minimum.reduce(
            [single[:, j], single[:, k], pair, np.maximum(0, 1 - gain)]
        )


def fixed_layers(d, h, mask=None, chosen=None):
    """Static two-ridge rival with arbitrary nonnegative weights on every scan.

    Exact NNLS by testing the unconstrained 3-vector projection and all
    boundary faces. No penalty for two radii or the extra weight per scan.
    """
    m = d["main"] if mask is None else mask
    w = weights(d["day"][m])
    v = unit(d["v"][m])
    p = unit(d["lsf"][m])
    ix = (
        np.arange(15, 196, 10)
        if chosen is None
        else np.rint(100 * np.array(chosen)).astype(int) - 25
    )
    sky = unit(h[:, ix] * p[:, None, :])
    a, b = np.triu_indices(len(ix), k=1)
    scores = [w @ loss(q) for q in three_rays(v, p, sky, a, b)]
    i = np.argmin(scores)
    best = (SCALE[ix[a[i]]], SCALE[ix[b[i]]], scores[i])
    print("two fixed layers, scales + loss", np.round(best, 5))
    return best


def repeat_pairs(d, m, tolerance=3):
    """Compare similar projections without reusing a visit group or any HST image.

    Match on geometry and date only. Allow a separate radius per sightline,
    either constant across the pair or scaled by the ratio of eruption ages.
    Each crossing still fits both brightnesses and the position independently.
    """
    day, pa, cl, fov, age = (d[k][m] for k in ("day", "pa", "cl", "fov", "age"))
    da = np.abs((pa[:, None] - pa + 90) % 180 - 90)
    i, j = np.where(
        (day - day[:, None] >= 365.25)
        & (da <= tolerance)
        & (cl[:, None] == cl)
        & (fov[:, None] == fov)
    )
    group = groups(day)
    used, pairs = set(), []
    for a, b in sorted(zip(i, j), key=lambda x: da[x]):
        if group[a] in used or group[b] in used:
            continue
        pairs.append((a, b))
        used.update((group[a], group[b]))
    if not pairs:
        return np.empty((0, 10))
    response = []
    for width in (0, -20, 20):
        p = d["lsf"].copy()
        if width:
            p[m] = shifted(d, m, width)
        response.append(loss(rings(dict(d, lsf=p), m)[0]))
    radius = RADII[np.argmin(response, axis=2)]
    table = []
    for a, b in pairs:
        ratio = age[b] / age[a]
        first, last = response[0][[a, b]]
        static = np.min(first + last)
        grow = np.min(first + np.interp(RADII * ratio, RADII, last, right=np.inf))
        table.append(
            [
                day[a],
                day[b],
                da[a, b],
                radius[0, a],
                radius[0, b],
                ratio,
                radius[0, b] / radius[0, a],
                static,
                grow,
                radius[:, b].min() - radius[:, a].max(),
            ]
        )
    return np.array(table)
