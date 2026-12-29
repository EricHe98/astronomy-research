"""Frequency and amplitude checks, including shape evolution and block errors."""

import numpy as np
from scipy.optimize import minimize_scalar
from search import Search, BANDS, base, waves, frequencies
from ground import P, EP, coefficients


def forecast(d):
    results = []
    for i, (p, t0) in enumerate(zip(P, EP)):
        s = Search(d, 24 / np.delete(P, i))
        f = 24 / p
        X = s.wave(f)
        ang = 2 * np.pi * f * (s.t[0] - t0)
        m = X @ np.array([-np.cos(ang), np.sin(ang)])
        beta = m @ s.r / (m @ m)
        q, c = s.fit(f)
        phase = ((np.arctan2(c[1], c[0]) + ang) / (2 * np.pi)) % 1 - 0.5
        rivals = [s.fit(24 / old)[0] for old in (11.162, 11.17, 11.549)]
        results.append(
            [beta, (m @ s.r) * beta / s.s**2, q, np.linalg.norm(c), phase, *rivals]
        )
    return np.array(results)


def roll(d):
    """Fixed phase of the September prediction with no per-season reset."""
    return ((d[:, 0] - EP[1]) * 24 / P[1] + 0.5) % 1 - 0.5


def deletes(t, days):
    groups = np.floor((t - t.min()) / days)
    return [groups != k for k in np.unique(groups)]


def jk(values):
    return np.std(values, axis=0) * np.sqrt(len(values) - 1)


def recover(d, rivals):
    s = Search(d, rivals)
    f, gain = s.peak(BANDS["B"])
    x = s.fit(f)[1]
    return np.array([24 / f, np.linalg.norm(x), *forecast(d)[1, [0, 4]]])


def trial(d):
    fa, fb, fc = frequencies(d).values()
    nuisance = [fa, fc]
    value = recover(d, nuisance)
    errs = []
    for width in [2.0, 4.0]:
        z = np.array([recover(d[j], nuisance) for j in deletes(d[:, 0], width)])
        z[:, 3] = value[3] + (z[:, 3] - value[3] + 0.5) % 1 - 0.5
        errs.append(jk(z))
    half = [recover(g, nuisance) for g in np.array_split(d, 2)]
    alt = [24 / Search(d, nuisance, h).peak(BANDS["B"])[0] for h in (1, 2, 3, 4, 6)]
    return value, np.max(errs, axis=0), np.array(half), np.array(alt)


def flex(d, pa, pb, nh=6, days=4):
    """Challenge a second clock with one freely changing disk profile.

    Share baseline knots. Change all harmonic coefficients independently
    from block to block. Compare marginal gains at the same complexity.
    """
    t, y, n = d.T
    b = np.floor((t - t[0]) / days)
    labels = np.unique(b)
    local = (b[:, None] == labels).astype(float)
    local = local[:, local.sum(0) > 80]

    def block(p, h):
        z = waves(t, 24 / p, h)
        return (z[:, None, :] * local[:, :, None]).reshape(len(t), -1)

    def cost(X):
        q = X * np.sqrt(n / n.max())[:, None]
        v = y * np.sqrt(n / n.max())
        e = v - q @ np.linalg.lstsq(q, v, rcond=None)[0]
        return e @ e

    a = block(pa, nh)
    b = block(pb, nh)
    X = base(t)
    ca = cost(np.column_stack([X, a]))
    cb = cost(np.column_stack([X, b]))
    both = cost(np.column_stack([X, a, b]))
    return np.array([(ca - both) / ca, (cb - both) / cb, ca / cb])


def mapcurve(d, nbin=24):
    # Subtract A, C and slow terms from the joint linear fit only.
    t, y, n = d.T
    _, v = coefficients(d)
    grp = np.floor((t - t[0]) / 2)
    phase = roll(d)
    idx = np.floor((phase + 0.5) * nbin).astype(int)
    pts = []
    for i in range(nbin):
        k = idx == i
        full = np.average(v[k], weights=n[k])
        g = np.unique(grp[k])
        vals = [np.average(v[k & (grp != l)], weights=n[k & (grp != l)]) for l in g]
        err = max(jk(vals), np.std(v[k]) / np.sqrt(k.sum()))
        pts.append([(i + 0.5) / nbin - 0.5, full, err, k.sum()])
    return np.array(pts)


def freeclock(data, h):
    # Reproduce the secondary forward extrapolation. Each camera has
    # equal normalized residual norm and unit-length design columns.
    runs = [Search(d, [24 / P[0], 24 / P[2]]) for d in data]

    def score(f):
        ll = []
        for s in runs:
            v = waves(np.r_[data[0][0, 0], s.t], f, h)[1:]
            z = s.remove(s.w[:, None] * v)
            ll.append((z / np.linalg.norm(z, axis=0), s.r / np.linalg.norm(s.r)))
        m = np.vstack([k[0] for k in ll])
        r = np.hstack([k[1] for k in ll])
        c = np.linalg.lstsq(m, r, rcond=None)[0]
        return -np.linalg.norm(m @ c) ** 2

    res = minimize_scalar(score, bounds=(2.106, 2.116), method="bounded")
    return 24 / res.x


def weak_limits(d):
    """Empirical envelope for a coherent third fundamental after removing A and B.
    Not an upper limit on individual cloud depths or short-lived signals.
    """
    fa, fb, _ = frequencies(d).values()
    s = Search(d, [fa, fb], nh=6)
    fs = s.grid(BANDS["C"])
    pinv = np.vstack([np.linalg.pinv(s.wave(f)) for f in fs])
    values = np.linalg.norm((pinv @ s.r).reshape(-1, 2), axis=1)
    sim = []
    for day in (1, 2, 4):
        ids = np.floor((s.t - s.t[0]) / day).astype(int)
        M = np.add.reduceat(pinv * s.r, np.r_[0, 1 + np.where(np.diff(ids))[0]], axis=1)
        rng = np.random.default_rng(3291 + day)
        signs = rng.choice([-1.0, 1.0], size=(M.shape[1], 4096))
        radii = np.linalg.norm((M @ signs).reshape((len(fs), 2, -1)), axis=1).max(0)
        sim.append(np.percentile(radii, 95))
    return values.max(), max(sim), values.max() + max(sim)


def physics(period=11.37):
    """Illustrative circular orbit, SI constants then solar units."""
    GM = 1.3271244e20 * 0.662
    R = 6.957e8
    r = (GM * (period * 3600 / (2 * np.pi)) ** 2) ** (1 / 3)
    v = (GM / r) ** 0.5
    return np.array(
        [
            r / R,
            r / 1000,
            v / 1000,
            2 * 0.0107 * R / v,
            7310 * np.sqrt(0.0107 * R / (2 * r)),
            r / R * 0.020 / (3 * 0.662),
        ]
    )


def coverage25(correct=None):
    """Counterexample using Table A1 and Fig. B.2, independent of measured flux.
    UTC start + total reported run length. Use the Earth center for the
    light-time correction (site term <0.022 s), rounded to the nearest second.
    """
    # Hours UTC since 2025-10-29 00 UT, and duration in hours.
    starts = np.array(
        [
            4 + 39 / 60 + 26.9 / 3600,
            5 + 22 / 60 + 13.4 / 3600,
            24 + 5 + 2 / 60 + 10.6 / 3600,
            24 + 6 + 22 / 60 + 14.1 / 3600,
            48 + 5 + 7 / 60 + 39.5 / 3600,
            48 + 5 + 45 / 60 + 58.7 / 3600,
            72 + 5 + 5 / 60 + 23.1 / 3600,
            96 + 5 + 21 / 60 + 6.5 / 3600,
            120 + 5 + 22 / 60 + 55.2 / 3600,
        ]
    )
    spans = np.array([2.01, 6.52, 2.59, 3.70, 5.59, 1.33, 5.56, 5.72, 5.65])
    # Difference TDB + barycentric correction minus UTC. See archive.py.
    offset = np.array([488, 488, 489, 489, 490, 490, 491, 492, 492])
    if correct is not None:
        np.testing.assert_array_equal(correct(starts), offset)
    start = starts + offset / 3600
    end = start + spans
    first = 24 * (3977.694061 - 3977.5) + 0.6 * 7.64
    centers = [first + np.arange(-1, 19) * p for p in (7.64, 11.46)]
    dist = [
        np.maximum(start[:, None] - c, c - end[:, None]).min(axis=0) for c in centers
    ]
    return start, end, centers, dist


def exact(s, band, days=2):
    """Enumerate block signs up to a global sign for the small two-day tests."""
    groups = np.floor((s.t - s.t[0]) / days).astype(int)
    g = s.grid(band)
    m = s.matrix(g)
    parts = np.add.reduceat(
        m * (s.r / s.s), np.r_[0, 1 + np.where(np.diff(groups))[0]], axis=1
    )
    n = parts.shape[1]
    signs = 1.0 - 2 * ((np.arange(2 ** (n - 1))[None, :] >> np.arange(n)[:, None]) & 1)
    power = ((parts @ signs).reshape(len(g), 2, -1) ** 2).sum(1).max(0)
    return int(np.sum(power >= power[0] - 1e-8)), len(power)


def challenge(d):
    # Test the original approximate timing, as well as the older seasons.
    # Compare residual energy with a common divisor for all B models.
    s = Search(d, 24 / P[[0, 2]])
    return np.array(
        [
            [period, s.fit(24 / period)[0]]
            for period in [P[1], 11.35, 11.162, 11.17, 11.549, 11.46, 5.63, 7.64]
        ]
    )
