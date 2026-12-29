"""Block uncertainty, mission offsets and residual curvature tests."""

import numpy as np
from scipy.optimize import least_squares
from velocity import Pieces, speed
from forecast import clocks, shifted, scores
from flares import Days


def group(t, days, origin=48000.0):
    return np.unique(np.floor((t - origin) / days), return_inverse=True)[1]


def jacobian(fun, p, steps):
    return np.stack(
        [(fun(p + q) - fun(p - q)) / (2 * h) for q, h in zip(np.diag(steps), steps)],
        axis=1,
    )


def cluster(res, J, g):
    # Linearized cluster sandwich. Keep each local trend fit entirely inside its cluster.
    U = np.array([np.bincount(g, w * res) for w in np.linalg.pinv(J)])
    return np.sqrt((U**2).sum(axis=1) * U.shape[1] / (U.shape[1] - 1)), U


def covariance(v, p, days=166):
    return cluster(
        v.resid(p),
        jacobian(v.resid, p, [0.0005, 0.000005, 0.001]),
        group(v.base, days)[v.idx],
    )


def sign_test(v, D, days=166, frac=0.0, n=16384):
    # Score for changing a fixed D, orthogonal to both fitted nuisance derivatives.
    p, c = v.fit(D=D)
    z = jacobian(v.resid, p, [0.0005, 0.000005, 0.001])
    g = z[:, -1] - z[:, :2] @ np.linalg.lstsq(z[:, :2], z[:, -1], rcond=None)[0]
    y = v.resid(p)
    j = group(v.base, days, 48000 + frac * days)[v.idx]
    u = np.bincount(j, g * y)
    sims = np.random.default_rng(928).choice([-1.0, 1.0], (n, len(u))) @ u
    return (
        len(u),
        u.sum() / np.linalg.norm(u),
        np.sum(abs(sims) >= abs(u.sum()) - 1.0e-10),
    )


def mixed(v, D=None):
    # Allow a different orbital phase zero in the BATSE portion of the data.
    base = v.fit(D=D)[0]

    def transform(x):
        return base + np.array([x[0], 0.001 * x[1], x[3] if D is None else 0.0])

    def fun(x):
        o = transform(x)
        d = speed(v.t - (v.src == 0) * x[2], v.span, o)
        return v.obs - v.project(v.freq * (v.v0 - d) / (1 + d))

    z = np.zeros(3 + (D is None))
    h = np.ones(len(z)) * 0.0005
    ans = least_squares(fun, z, jac=lambda p: jacobian(fun, p, h))
    assert ans.success
    se, _ = cluster(ans.fun, ans.jac, group(v.base, 166)[v.idx])
    return transform(ans.x), ans.x[2], 2 * ans.cost, se


def delete(v, days=365.25):
    # Nonlinear one-block deletions, never resampling individual frequencies.
    p, _ = v.fit()
    g = group(v.base, days)
    out = []
    for j in np.unique(g):
        k = g[v.idx] != j
        scale = np.array([0.1, 0.001, 1.0])
        fn = lambda z: v.resid(p + scale * z)[k]
        r = least_squares(
            fn, np.zeros(3), jac=lambda z: jacobian(fn, z, [0.0005] * 3), ftol=1.0e-8
        )
        assert r.success
        out.append(p + scale * r.x)
    a = np.array(out)
    return a, np.std(a, axis=0) * np.sqrt(len(a) - 1)


def phasing(v, p, chunk=730.5):
    # Profile a free shift in each chunk. Fit only data and local shifts, with no epoch priors.
    from scipy.optimize import minimize_scalar

    idx = group(v.base, chunk, 48300)
    out = []
    for k in np.unique(idx):
        use = idx == k
        if use.sum() < 4:
            continue

        def fn(dt):
            q = p.copy()
            q[0] += dt
            y = v.resid(q)
            return np.bincount(v.idx, y * y)[use]

        fits = minimize_scalar(
            lambda dt: fn(dt).sum(), bounds=(-5.0, 5.0), method="bounded"
        )
        dt = fits.x
        u = (fn(dt + 0.01) - fn(dt - 0.01)) / 0.02
        den = (fn(dt + 0.01) + fn(dt - 0.01) - 2 * fn(dt)).sum() / 0.0001
        out.append([v.base[use].mean(), use.sum(), dt, np.linalg.norm(u) / den])
    return np.array(out)


def scale(v, p):
    tpl = v.template(p)
    gain = (v.obs @ tpl) / (tpl @ tpl)
    err, _ = cluster(v.obs - tpl * gain, tpl[:, None], v.idx)
    return np.array([gain, err[0]])


def dates(q, n):
    return q[0] + q[1] * (n + 0.5e-6 * q[2] * n**2)


def study(x, r, sw, floor=0.08, h=8, minrows=24):
    # Recompute every training ephemeris and both tests, including relative phase.
    early = Days(sw[sw[:, 0] <= 59927], minrows)
    late = Days(sw[sw[:, 0] > 59927], minrows)
    pred = clocks(Pieces(x[:, :6], floor=floor))
    pulse = Pieces(r[:, :6], floor=floor)
    a = scores(pulse, pred)
    b = [late.compare(q, early.ref(q, h)) for q in pred]
    c = np.stack([o[0] for o in b])
    return np.array(
        [
            (a - a[0]).sum(axis=1),
            [shifted(pulse, q)[0] for q in pred],
            (c - c[0]).sum(axis=1),
            [o[1] for o in b],
            [o[2] for o in b],
            dates(pred.T, 189),
        ]
    )


def joint_delete(x, r, sw, length=365.25, floor=0.08):
    # Drop intact pieces from all instruments in the same calendar interval.
    def tag(t):
        mid = 53531.65 + 41.48 * np.floor((t - 53531.65) / 41.48 + 0.5)
        return np.floor((mid - 48000) / length)

    a, b, c = [tag(z[:, 0]) for z in [x, r, sw]]
    vals = []
    for j in np.unique(np.r_[a, b, c]):
        vals.append(study(x[a != j], r[b != j], sw[c != j], floor))
    return np.array(vals)
