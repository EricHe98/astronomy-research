"""Error envelopes for the original angular test and the later illumination test."""

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

from measure import accepted, angles, center, compare, lane_profiles, outer


def angle_result(a, b):
    x, f, g = compare(a, b)
    y = angles(x)
    matched = np.where(accepted(f) & accepted(g), g[:, :, 0] - f[:, :, 0], np.nan)[
        :, 6:
    ]
    drops = np.array(
        [
            angles(np.nanmedian(matched[:, np.arange(6) // 2 != i], axis=1))
            for i in range(3)
        ]
    )
    jack = drops.std(0) * np.sqrt(2)
    variants = np.array(
        [
            angles(compare(a, b, **kw)[0])
            for kw in (
                {"limit": 30},
                {"edge": 3},
                {"edge": 8},
                *[{"jitter": z} for z in [(0, 0.1), (0, -0.1), (0.1, 0), (-0.1, 0)]],
            )
        ]
    )
    return (
        y,
        np.maximum.reduce([np.full(4, 1.6), jack, np.max(abs(variants - y), axis=0)]),
        jack,
        variants,
    )


def register(m):
    # Fit three independent off-axis light concentrations. Use the
    # coordinate-wise median shift from the 2018 reference pattern.
    ref = np.array([[7.92, 3.88], [-17.6, -14.9], [-13.8, 20.5]])
    y, x = (np.indices((361, 361)) - 180) * 0.12

    def positions(im):
        result = []
        for e, n in ref:
            mask = np.hypot(-x - e, y - n) < 1.0
            sky = np.nanmedian(im[mask])
            w = np.where(mask & (im > sky), np.minimum(im - sky, 500), 0.0)
            result.append([np.average(q, weights=w) for q in (-x, y)])
        return np.array(result)

    initial = positions(m["h18"]) - center(m["h18"])
    return {k: np.median(positions(a) - initial, axis=0) for k, a in m.items()}


def spikes(a, cen):
    # Sixfold pattern from the image, not from the science sector.
    ang = np.deg2rad(np.arange(0, 360, 0.25))
    r = np.arange(7, 17, 0.1)[:, None]
    e, n = cen
    z = map_coordinates(
        a,
        [180 + (n + r * np.cos(ang)) / 0.12, 180 - (e + r * np.sin(ang)) / 0.12],
        order=1,
        cval=np.nan,
    )
    log = np.log(z)
    excess = log - (np.roll(log, 16, axis=1) + np.roll(log, -16, axis=1)) / 2
    score = np.nanmedian(np.nanmedian(excess, axis=0).reshape(6, -1), axis=0)
    i = np.nanargmax(score)
    return i * 0.25, score[i]


def patch(a, c, th, r):
    e, n = c
    return map_coordinates(
        a,
        [
            180 + (n + r * np.cos(np.deg2rad(th))) / 0.12,
            180 - (e + r * np.sin(np.deg2rad(th))) / 0.12,
        ],
        order=1,
        cval=np.nan,
    )


def alternatives(m, t1, t2):
    a, b = m[t1], m[t2]
    reg = register(m)
    u, v = reg[t1], reg[t2]
    modes, raw = lane_profiles(a, b, origins=(u, v))
    corrected = outer(modes)[202]
    # Shift comparison away from the 2023 spoke at PA 191. Use a
    # linear interpolation of the angular trend to predict PA 202.
    clean = np.nanmedian((raw[202] - (12 * raw[180] + 22 * raw[214]) / 34)[6:])
    sky = np.arange(360)[None, :]
    radii = np.arange(12.25, 18, 0.5)[:, None]
    old, new = patch(a, u, sky, radii), patch(b, v, sky, radii)
    drift = np.stack(
        [
            np.ones_like(old),
            radii * np.sin(np.deg2rad(sky)) / 18,
            radii * np.cos(np.deg2rad(sky)) / 18,
        ],
        axis=-1,
    )
    good = (old > 0) & (new > 0) & (old < 8) & (new < 8) & (abs(sky - 202) > 23)

    # Fit a global gain plus a tilted additive sky on the rest of the annulus.
    def model(coeff):
        return old * coeff[0] + drift @ coeff[1:]

    fit = least_squares(
        lambda x: (model(x) - new)[good],
        [1.0, 0.0, 0.0, 0.0],
        loss="soft_l1",
        f_scale=0.055,
    )
    assert fit.success

    def score(d):
        q = np.nanmedian(d[:, 199:206], axis=1)
        bg = (
            12 * np.nanmedian(d[:, 177:184], axis=1)
            + 22 * np.nanmedian(d[:, 211:218], axis=1)
        ) / 34
        return np.nanmedian(q - bg)

    with np.errstate(invalid="ignore", divide="ignore"):
        residual = score(np.log(new / model(fit.x)))
    return corrected, clean, residual


def sample(m, t1, t2):
    a, b = m[t1], m[t2]
    v, _raw = lane_profiles(a, b)
    scores = outer(v)
    x = scores[202]
    rank = (scores >= x).sum()
    n = np.isfinite(scores).sum()
    npos = (v[202, 6:] > 0).sum()
    passed = (x > 0.10) and rank <= 0.05 * n and npos >= 4
    variants = np.array(
        [
            outer(lane_profiles(a, b, w, s)[0])[202]
            for w, s in [(2, 12), (4, 12), (3, 10), (3, 14)]
        ]
    )
    extra = np.array(alternatives(m, t1, t2))
    dropped = np.array(
        [np.nanmedian(v[202, 6:][np.arange(6) // 2 != i]) for i in range(3)]
    )
    scatter = np.nanpercentile(abs(scores - np.nanmedian(scores)), 68)
    err = max(
        np.std(dropped) * np.sqrt(2),
        scatter,
        np.max(abs(x - variants)),
        np.max(abs(x - extra)),
    )
    return x, rank, n, npos, passed, err, variants, extra, scatter


PAIRS = [
    ("h17", "h18"),
    ("h18", "color"),
    ("23f210m", "25f210m"),
    ("23f360m", "25f360m"),
    ("23f140m", "25f162m"),
    ("23f210m", "24f200w"),
    ("24f200w", "25f210m"),
    ("23f360m", "24f360m"),
    ("24f360m", "25f360m"),
    ("24f200w", "24f212n"),
    ("23f210m", "24f212n"),
    ("24f212n", "25f210m"),
]


def surface(m, scales):
    from measure import sectors

    def power(k):
        a = m[k]
        th = np.arange(175, 230.1, 0.25)
        r = np.arange(5.05, 19.05, 0.1)[:, None]
        return sectors(patch(a, center(a), th, r)) * scales[k]

    first, end = map(power, ["23f210m", "25f210m"])
    medians = np.array([np.median(im[:, 6:], 1) for im in (first, end)])
    result = {}
    with np.load("shadow.npz") as hd:
        for key in hd.files:
            if key.startswith("tile"):
                left, c, right = np.log(end / hd[key])
                result[key] = c - 0.5 * (left + right)
    return medians, result


def rotation(a, shift):
    # A kinematic stress test, including the texture of the cloud and the spikes.
    # A positive shift puts the old profile at PA t - shift onto PA t.
    return outer(lane_profiles(a, a, shift=shift)[0])


def color_checks(m):
    for k1, k2 in [
        ("23f210m", "23f140m"),
        ("25f210m", "25f162m"),
        ("23f210m", "23f360m"),
        ("25f210m", "25f360m"),
    ]:
        print(
            "Within program",
            k1,
            k2,
            round(outer(lane_profiles(m[k1], m[k2])[0])[202], 4),
        )


def ls(t, y, p=695, ids=None):
    t, y = np.array(t), np.array(y)
    arg = 2 * np.pi * (t - 58000) / p
    h = np.column_stack([np.cos(arg), np.sin(arg)])
    if ids is None:
        ids = t * 0
    n = (np.array(ids)[:, None] == np.unique(ids)).astype(float)
    a = np.column_stack([h, n])
    x = np.linalg.lstsq(a, y, rcond=None)[0]
    base = y - n @ np.linalg.lstsq(n, y, rcond=None)[0]
    return (
        np.hypot(*x[:2]),
        np.arctan2(x[1], x[0]) / (2 * np.pi) % 1,
        1 - np.sum((y - a @ x) ** 2) / np.sum(base**2),
    )


def periods():
    import csv
    from itertools import product
    from pathlib import Path

    a = np.array(
        [
            (r["band"], int(r["id"]), float(r["mjd"]), float(r["mag"]))
            for r in csv.DictReader(
                Path("optical.csv").read_text(encoding="utf8").splitlines()
            )
        ],
        dtype=[("band", "U1"), ("id", "i8"), ("mjd", "f8"), ("mag", "f8")],
    )
    out = []
    for band in ["G", "g", "r"]:
        v = a[a["band"] == band]

        def fit(v, p):
            return np.array(ls(v["mjd"], v["mag"], p, v["id"]))

        d = fit(v, 695)
        b = np.floor((v["mjd"] - 57023.0) / 365.25).astype(int)
        ids = np.unique(b)
        drop = np.array([fit(v[b != s], 695) for s in ids])
        se = np.std(drop, axis=0) * np.sqrt(len(ids) - 1)
        best = max((fit(v, p)[2], p) for p in range(350, 1050))
        alt = [
            fit(v, p)[2]
            for p in (
                365.25,
                730.5,
                1 / (1 / 365.25 + 1 / 695),
                1 / (1 / 365.25 - 1 / 695),
            )
        ]
        print(
            band,
            len(v),
            len(ids),
            np.round(d, 4),
            np.round(se, 4),
            best[1],
            round(best[0], 4),
            "aliases",
            np.round(alt, 3),
        )
        means = np.array([np.mean(v["mag"][v["id"] == j]) for j in v["id"]])
        # Season signs preserve cadence, short-term correlations and the observed set of magnitudes within a block, up to reflection.
        signs = np.array(list(product((-1, 1), repeat=len(ids))))
        flips = signs[:, np.searchsorted(ids, b)]
        null = np.array(
            [
                ls(v["mjd"], means + flip * (v["mag"] - means), 695, v["id"])[2]
                for flip in flips
            ]
        )
        print("exceedances at catalog period", sum(null >= d[2] - 1e-10), len(null))
        out.append((d, se))
    return out


def smooth_shift(a, shift):
    """Shift just the fitted western trough over a fixed multiplicative sky."""
    from measure import AXIS, cuts, fits

    west = fits(cuts(a))[1, 6:]
    assert accepted(west).all()
    p, d, s, _ = west.T
    assert np.all(d < 1)
    theta = np.arange(360)[:, None, None] + np.arange(-3.0, 3.1, 0.5)[None, :, None]

    def trans(turn):
        return 1 - d * np.exp(-0.5 * ((theta - turn - AXIS[1] - p) / s) ** 2)

    ratio = np.median(np.log(trans(shift) / trans(0)), axis=1)
    return np.median(
        ratio - 0.5 * (np.roll(ratio, 12, axis=0) + np.roll(ratio, -12, axis=0)), axis=1
    )


def detector_scores(rays, mjd, select=None):
    """Compare the two F210M image sets on the detector, without drizzled fluxes."""
    import warnings

    if select is None:
        select = np.ones(len(mjd), bool)
    later = mjd > 60600
    flux = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for time in (~later, later):
            combined = np.nanmedian(rays[time & select], axis=0)
            angle = np.nanmedian(combined, axis=2)
            angle[np.isfinite(combined).sum(2) < 5] = np.nan
            by_radius = np.nanmedian(angle, axis=2)
            by_radius[np.isfinite(angle).sum(2) < 13] = np.nan
            flux.append(by_radius)
        a, b, c, d = np.log(flux[1] / flux[0])
        # 180° replaces 190° for the off-spike check, hence unequal interpolation.
        scores = np.array([c - (b + d) / 2, c - (12 * a + 22 * d) / 34])
        return np.where(
            np.isfinite(scores).sum(1) >= 4, np.nanmedian(scores, axis=1), np.nan
        )


def detector_control(m, rays, mjd, depth):
    """Pass a single sky with a specified localized gain through changing footprints."""
    angles = np.array([180, 190, 202, 214])[:, None, None, None] + np.arange(
        -3.0, 3.01, 0.25
    )
    radius = np.arange(12.05, 18.0, 0.1).reshape(1, 6, 10, 1)
    sky = patch(m["23f210m"], center(m["23f210m"]), angles, radius)
    # An independent raised cosine with a 6° half-width, offset 1.5° from the selected direction.
    shape = (
        np.maximum(0, np.cos(np.pi / 2 * np.minimum(1, abs(angles - 203.5) / 6))) ** 2
    )
    changed = sky * np.exp(depth * shape)
    planted = np.where((mjd > 60600)[:, None, None, None, None], changed, sky)
    source = np.where(np.isfinite(rays), planted, np.nan)
    truth = detector_scores(planted, mjd)
    return truth, detector_scores(source, mjd), detector_pairs(source, mjd)


def detector_pairs(rays, mjd):
    nums = np.arange(len(mjd))
    return np.array(
        [
            detector_scores(rays, mjd, (nums == i) | (nums == j))[0]
            for i in nums[mjd < 60600]
            for j in nums[mjd > 60600]
        ]
    )
