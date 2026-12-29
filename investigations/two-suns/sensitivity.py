"""Sensitivity to actual dilution, timing asymmetry and alternative clocks."""

import numpy as np
from common import curvature
from compare import differences, series, fit, test


def recalibrate(fake):
    # Use actual per-event depth and off-eclipse changes in the target aperture.
    # No smaller error than the original control rule.
    factors = []
    for k in (0, 1):
        v = fake[(fake[:, 2] == k) & np.isfinite(fake[:, 6])]
        factors.append([v[:, 6].std(), np.sqrt(np.mean((v[:, 6] / v[:, 7]) ** 2))])
    return np.array(factors)


def stress(rows, cal, fake):
    t = series(rows, cal)
    f = recalibrate(fake)
    raw = np.array([r["err"] for r in rows if r["status"] == "ok"])
    t.e = np.maximum(t.e, np.maximum(f[t.k, 0], f[t.k, 1] * raw))
    return t


def resample(K, T, P, fake):
    # Reuse entire translated windows within season. Require at least one
    # usable event of BOTH types. Treat the resulting templates as a finite
    # sensitivity experiment, not 16384 independent observations.
    D = differences(K, T, P)
    rng = np.random.default_rng(76002)
    shifts = np.unique(fake[:, 4])
    error = []
    for sec in D[:, 0]:
        m = T.group == sec
        a = fake[(fake[:, 1] == sec) & np.isfinite(fake[:, 6])]
        vals = []
        for i in shifts:
            b = a[a[:, 4] == i]
            by = {(int(k), int(c)): v for k, c, _, _, v in b[:, 2:7]}
            errs = np.array([by.get((k, c), np.nan) for k, c in zip(T.k, T.c)])
            w = m * np.isfinite(errs) / T.e**2
            if any(not w[T.k == j].sum() for j in (0, 1)):
                continue
            vals.append(
                sum(
                    (2 * j - 1) * np.nansum(errs * w * (T.k == j)) / w[T.k == j].sum()
                    for j in [0, 1]
                )
            )
        error.append(np.array(vals))
    draws = np.array(
        [rng.choice(v, 16384) + rng.normal(0.0, 25.0, 16384) for v in error]
    ).T
    e, y, g, f = D.T[4:]
    d = f - g
    info = sum((d / e) ** 2)
    out = []
    for m in (0.0, 1.0):
        q = draws + m * d
        scale = q @ (d / e**2) / info
        z = (2 * q * d - d * d) / e**2
        gain = z.sum(1)
        out.append(
            [
                np.mean(scale),
                np.std(scale),
                sum((gain >= 9) & (gain - z.max(1) > 0) & (scale * np.sqrt(info) >= 3)),
                sum(scale >= test(D)[5]),
            ]
        )
    return np.array(out), np.array([[len(v), np.mean(v), np.std(v)] for v in error])


def rivals(K, T, P):
    X, y, e, g, b = curvature(K, T, P, return_data=True)
    x = X[:, 2]

    def score(X):
        w = e
        for _ in range(12):
            b = fit(X, y, w)
            z = (y - X @ b) / e
            w = e * (1 + (z / 2.5) ** 2) ** 0.25
        return np.sum(12.5 * (np.sqrt(1 + (z / 2.5) ** 2) - 1)), b[-1]

    def add(col):
        return score(np.column_stack([X[:, :-1], col]))

    # Linear change, single mission jump, a change of binary period, parabola.
    steps = np.array(
        [
            [t, *add(np.maximum(0, x - t))]
            for t in np.arange(x[g < 100].max(), x[g >= 100].min(), 0.02)
        ]
    )
    return score(X[:, :-1]), add(g >= 100), steps[steps[:, 1].argmin()], score(X)


def perturbations(n):
    from orbits import STAR, predictions

    # One-parameter changes, no access to the joint discovery posterior.
    delta = {34: (0.081, 0.007, 0.021, 2.5), 35: (0.105, 0.011, 0.021, 2.7)}[n]
    for j in range(4):
        for sign in [-1, 1]:
            p = list(STAR[n].outer)
            p[j] += sign * delta[j]
            yield predictions(n, outer=p)
    for m in [0.8, 1.2]:
        yield predictions(n, mult=m)


def short_waves(K, P):
    # Can an arbitrary constant apsidal rate match the short oscillations?
    # Remove affine terms independently for each eclipse sequence.
    X = K.design()
    A = np.column_stack([X, K.k * X[:, 2]])
    y = K.y - K.pull(P[1])
    v = K.pull(P[2] - P[1])

    def solve(t):
        a = A[t]
        b = np.column_stack([a, v[t]])

        def stat(x):
            return np.sum(((y[t] - x @ fit(x, y[t], K.e[t])) / K.e[t]) ** 2)

        z = np.linalg.lstsq(b / K.e[t, None], y[t] / K.e[t], rcond=None)[0]
        return np.array(
            [
                stat(a),
                stat(b),
                z[-1],
                np.linalg.inv((b / K.e[t, None]).T @ (b / K.e[t, None]))[-1, -1] ** 0.5,
            ]
        )

    q = solve(np.ones(len(y), bool))
    drops = np.array([solve(K.group != g) for g in np.unique(K.group)])
    return np.r_[
        q,
        drops[:, 2].std() * np.sqrt(len(drops) - 1),
        np.min(drops[:, 0] - drops[:, 1]),
    ]


def classical(n, k2=0.01, vsini=5.0):
    from orbits import STAR, G, RS, C

    s = STAR[n]
    p, es, ec, *_ = s.binary
    a = (G * sum(s.m) * (p / (2 * np.pi)) ** 2) ** (1 / 3)
    e2 = es**2 + ec**2
    f = (1 - e2) ** -2
    g = (1 + 1.5 * e2 + 0.125 * e2 * e2) / (1 - e2) ** 5
    gr = 3 * G * sum(s.m) / (a * C**2 * (1 - e2))
    td = rot = 0.0
    for i in [0, 1]:
        r = RS * s.r[i]
        q = s.m[1 - i] / s.m[i]
        spin = vsini * 86400 / 149597870.7 / (2 * np.pi * r / p)
        td += k2 * (r / a) ** 5 * 15 * q * g
        rot += k2 * (r / a) ** 5 * (1 + q) * f * spin**2
    return np.array([td / gr, rot / gr, gr])


def velocities(n, x):
    # Weighted by mass, then equal weight per 2011 night. Require components
    # separated by at least 20 km/s by the published orbit for this comparison.
    from orbits import STAR

    center = x[:, :, 2]
    pred = x[:, 0, :2]
    ok = abs(pred[:, 0] - pred[:, 1]) > 20
    h = 7 if n == 35 else 4
    assert ok[:h].all() and ok[-1]
    assert np.allclose(center, np.average(x[:, :, 4:6], weights=STAR[n].m, axis=2))
    err = center[:h, 0].std(ddof=1)
    a = center[:h].mean(0)
    d = center[h:] - a
    # A single later epoch cannot average down night to night calibration scatter.
    # Include the internal extraction error as a lower bound.
    m = STAR[n].m
    dm = [0.0033, 0.0022] if n == 34 else [0.0053, 0.0045]
    ratio = np.hypot(*np.divide(dm, m)) * np.prod(m) / sum(m) ** 2
    dv = x[:, 0, 4] - x[:, 0, 5]
    sigma = np.hypot(err / np.sqrt(h), np.maximum(err, x[h:, 0, 3]))
    sigma = np.hypot(sigma, (dv[h:] - dv[:h].mean()) * ratio)
    sigma = np.hypot(sigma, np.max(abs(d[:, :3] - d[:, 0, None]), axis=1))
    return a, err, d, sigma, ok[h:]


def external(n):
    # HIRES pairs, Jurado et al. arXiv:2408.15320 Tables 3,4.
    from orbits import STAR

    a = {
        34: [
            [35.129, -25.236],
            [55.253, -52.495],
            [63.306, -57.188],
            [-26.138, 34.299],
            [-36.132, 44.948],
        ],
        35: [
            [36.859, 10.176],
            [58.966, -23.5288],
            [65.542, -26.487],
            [41.413, -0.332],
            [-9.559, 56.098],
            [57.209, -15.385],
            [63.960, -22.450],
            [43.35076, -1.82994],
        ],
    }
    x = np.average(a[n], axis=1, weights=STAR[n].m)
    return np.r_[x[-1] - x[:-1].mean(), x[:-1].std(ddof=1)]


def joint(K, T, P):
    X, y, e, g, b = curvature(K, T, P, return_data=True)
    f = fit(X[g < 100, :-1], y[g < 100], e[g < 100])
    zero = X[:, :-1] @ f
    # Observed minus *Kepler-only* prediction. Compare the same forecast
    # with a new shared curvature and with an instantaneous period change.
    return X, y - zero, e, g, X @ b - zero


def short(K, a):
    # Paired high cadence minus long cadence (seconds).
    out = []
    for kind in (0, 1):
        L = {(k, c): t for k, c, t in zip(K.k, K.c, K.y)}
        d = np.array([s - L[k, c] for k, c, g, s, e in a if k == kind and (k, c) in L])
        out.append([len(d), np.median(d), d.std()])
    return np.array(out)
