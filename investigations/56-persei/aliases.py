"""Frequency search and uncertainty checks at the observing-day level."""

import numpy as np
from scipy.optimize import least_squares
from split import line, FROZEN
from calibrate import REF


def group(t):
    return np.cumsum(np.r_[True, np.diff(t) > 1]) - 1


def collapse(t, z):
    g = group(t)
    return np.array([[np.mean(t[g == i]), np.mean(z[g == i])] for i in np.unique(g)]).T


def bank(t, y, n=1024, seed=561902):
    # One exact floating-mean sinusoid in squared separation per trial.
    # Permute whole visiting-day means, same time window and full search.
    t, y = collapse(t, y)
    rng = np.random.default_rng(seed)
    a = np.stack([y, *[rng.permutation(y) for _ in range(n)]])
    a -= a.mean(1)[:, None]
    a = (a / np.linalg.norm(a, axis=1)[:, None]).astype("f4")
    freq = np.arange(0.005, 2.2, 0.000025)
    maximum = np.zeros(n + 1)
    scores = []
    for i in range(0, len(freq), 2048):
        p = (freq[i : i + 2048, None] * (t - REF)) * 2 * np.pi
        c, s = np.cos(p), np.sin(p)
        c -= c.mean(1)[:, None]
        s -= s.mean(1)[:, None]
        c /= np.linalg.norm(c, axis=1)[:, None]
        s -= (s * c).sum(axis=1)[:, None] * c
        s /= np.linalg.norm(s, axis=1)[:, None]
        power = (c.astype("f4") @ a.T) ** 2 + (s.astype("f4") @ a.T) ** 2
        maximum = np.maximum(maximum, power.max(axis=0))
        scores.extend(power[:, 0])
    scores = np.array(scores)
    return freq[np.argmax(scores)], maximum


def local(t, y, p=FROZEN[0], window=0.00040):
    # Keep each local cycle-count valley distinct.
    a = p[0]

    def res(q):
        return abs(line(t, q)) - y

    v = least_squares(
        res,
        p,
        bounds=(
            [a - window * a * a, 0, -2, -10, 4],
            [a + window * a * a, 0.88, 2, 10, 180],
        ),
        x_scale="jac",
    )
    return v.x, 2 * v.cost


def leave(t, y, clocks=FROZEN[[0, 2, 3]]):
    lab = group(t)
    out = []
    for i in np.unique(lab):
        k = lab != i
        rows = []
        for p in clocks:
            z, s = local(t[k], y[k], p)
            r = abs(line(t[~k], z)) - y[~k]
            rows.append([z[0], r @ r, *abs(line(EXT, z))])
        out.append(rows)
    return np.array(out)


EXT = np.array([56334.9973872, 56904.1677786])


def blind(f):
    # Label-free shape statistic. Absorption gradient energy falls with
    # widening. Divide by integrated line power. No dates/labels/templates.
    x = 846 + 0.025 * np.arange(f.shape[1])
    ok = np.isfinite(f).all(axis=0) & (x > 846.6) & (x < 869.4)
    for rest in (850.035, 854.444, 866.452):
        ok &= abs(x - rest) > 0.7
    mask = ok[2:] & ok[:-2] & ok[1:-1]
    return -np.sum((f[:, 2:] - f[:, :-2])[:, mask] ** 2, axis=1) / np.sum(
        (1 - f[:, 1:-1][:, mask]) ** 2, axis=1
    )


def shape(f):
    # Neither the class of an exposure nor its time enters this decomposition.
    # The even, line-width direction is the second derivative of the median.
    from scipy.ndimage import gaussian_filter1d

    x = 846 + 0.025 * np.arange(f.shape[1])
    ok = np.isfinite(f).all(axis=0) & (x > 846.6) & (x < 869.4)
    for rest in (850.035, 854.444, 866.452):
        ok &= abs(x - rest) > 0.7
    vals = f[:, ok]
    y = vals - vals.mean(axis=0)
    med = np.median(vals, axis=0)
    stream = f.copy()
    for s in stream:
        q = np.isfinite(s)
        s[~q] = np.interp(x[~q], x[q], s[q])
    tmp = gaussian_filter1d(np.median(stream, axis=0), 0.75)
    d1 = np.gradient(tmp)[ok]
    d2 = np.gradient(np.gradient(tmp))[ok]
    A = np.c_[np.ones(ok.sum()), x[ok] - 858, med, d1]
    r = y - (A @ np.linalg.lstsq(A, y.T, rcond=None)[0]).T
    m = np.linalg.svd(r, full_matrices=False)
    return r @ d2, m[0][:, 0], m[1][0] ** 2 / np.sum(m[1] ** 2)


def explore(t, z, number=50):
    """Secondary alias screen. Include the first four harmonics as possible peaks."""
    from astropy.timeseries import LombScargle
    from scipy.signal import find_peaks

    freq = np.arange(0.005, 2.2, 0.000025)
    power = LombScargle(t, z * z).power(
        freq, method="fast", assume_regular_frequency=True
    )
    peaks = find_peaks(power, distance=15)[0]
    candidates = peaks[np.argsort(-power[peaks])[:number]]
    p = np.unique(np.concatenate([h / freq[candidates] for h in (1, 2, 3, 4)]))
    p = p[(p > 0.90) & (p < 400)]
    p = np.unique(np.r_[p, FROZEN[:, 0], 8.4022445, 33.608978])
    # Uniform grid of phases/eccentricities. At each geometry solve K exactly.
    e, phase, w = np.meshgrid(
        [0.0, 0.23, 0.45, 0.65, 0.8],
        np.arange(24) / 24 - 0.5,
        np.pi * np.arange(12) / 12,
        indexing="ij",
    )
    ang = (np.arange(24) / 24 - 0.5)[None, :, None]
    ec = np.array([0.0, 0.23, 0.45, 0.65, 0.8])[:, None, None]
    out = []
    for P in p:
        M = 2 * np.pi * ((t - REF) / P - ang)
        E = M
        for _ in range(9):
            E = E - (E - ec * np.sin(E) - M) / (1 - ec * np.cos(E))
        nu = np.arctan2(np.sin(E) * np.sqrt(1 - ec**2), np.cos(E) - ec)
        r = abs(
            np.cos(nu[:, :, None, :] + w[:, :, :, None])
            + e[:, :, :, None] * np.cos(w[:, :, :, None])
        )
        r = r.reshape(-1, len(t))
        K = np.clip((r @ z) / (r * r).sum(axis=1), 5, 165)
        score = np.sum((r * K[:, None] - z) ** 2, axis=1)
        k = np.argmin(score)
        out.append(
            (score[k], np.r_[P, e.ravel()[k], phase.ravel()[k], w.ravel()[k], K[k]])
        )
    best = []
    for _, q in sorted(out, key=lambda a: a[0])[:60]:
        a, r = local(t, z, q, window=0.00032)
        best.append([r, *a, *abs(line(EXT, a))])
    return np.array(sorted(best))


def compare(t, y, v):
    # Bias checks against a non-zero template width,
    # season correlations and the spectrograph scanning direction.
    t = np.asarray(t)
    theta = v["angle"].to_numpy()
    rows = []
    for z in (
        y,
        np.hypot(y, 5),
        np.hypot(y, 10),
        np.hypot(y, 15),
        np.clip(y**2 - 25, 0, None) ** 0.5,
    ):
        p, c = local(t, z)
        rows.append([*p, c, *abs(line(EXT, p))])
    year = np.floor((t - REF) / 365.25)
    seasons = np.array([local(t[year != i], y[year != i])[0] for i in np.unique(year)])
    good = np.isfinite(theta)
    z = y[good] ** 2
    a = np.deg2rad(theta[good]) * 2
    x = np.column_stack(
        [np.ones(len(z)), np.cos(a), np.sin(a), np.cos(2 * a), np.sin(2 * a)]
    )
    r = z - x @ np.linalg.lstsq(x, z, rcond=None)[0]
    l = line(t[good], FROZEN[0]) ** 2
    joint = np.c_[x, l]
    resid = z - joint @ np.linalg.lstsq(joint, z, rcond=None)[0]
    return (
        np.array(rows),
        seasons,
        1 - np.array([np.var(r), np.var(z - l), np.var(resid)]) / np.var(z),
    )


def windows(v):
    from astropy.time import Time

    t = v.mjd.values
    y = v.separation.values
    alt, years, _ = compare(t, y, v)
    group_id = group(t)
    test = [local(t[group_id != i], y[group_id != i])[0] for i in np.unique(group_id)]
    # Prograde and retrograde labels give the same separation.
    p = np.vstack([alt[:, :5], years, test])
    dates = np.arange(61200.0, 61700.0)
    dates = dates[(dates >= Time("2027-01-01").mjd) & (dates < Time("2027-03-01").mjd)]
    y = np.array([abs(line(dates, q)) for q in p])
    out = np.c_[
        dates,
        abs(line(dates, FROZEN[0])),
        y.min(axis=0),
        y.max(axis=0),
        abs(line(dates, FROZEN[1])),
    ]
    r = np.array([abs(line(dates, q)) for q in catalogue()])
    return np.c_[out, np.min(r, axis=0), np.max(r, axis=0), abs(line(dates, FROZEN[3]))]


def catalogue():
    from itertools import product

    # Catalogue sensitivity grid, NOT a covariance-based probability.
    # Published ±1 marginal errors in P, T0, e, omega and the two K.
    r = []
    for i, j, k, l, m in product([-1, 1], repeat=5):
        P = FROZEN[1, 0] + i * 0.00032511546
        q = [
            P,
            FROZEN[1, 1] + j * 0.02322778,
            (57936.375 - 0.331224134355949 + k * 0.02673051 - REF) / P,
            FROZEN[1, 3] + np.deg2rad(l * 2.8064978),
            FROZEN[1, 4] + m * (3.0534892 + 2.1565063),
        ]
        r.append(q)
    return [*r, FROZEN[1]]
