"""Retrospective tests for accretion and for the change in apparent torque."""

import numpy as np
from scipy.optimize import least_squares
from velocity import GBM, Pieces, speed, cycles
from forecast import scores, shifted
from stress import level
from blocks import cluster, group, jacobian, covariance, scale
from flares import Days, waves, recurrence


def cut(x, phase, width):
    # Remove any interval overlapping the nominated window.
    n = cycles(x[:, 0], 53531.8, 41.478, -1.98)
    return abs((n - phase + 0.5) % 1 - 0.5) > width + x[:, 3] / (2 * 41.48)


def leverage(v, p):
    z = jacobian(v.resid, p, [0.0005, 0.000005, 0.001])
    g = z[:, -1] - z[:, :2] @ np.linalg.lstsq(z[:, :2], z[:, -1], rcond=None)[0]
    return g @ g


def recut(x):
    v = level(x)
    p, c = v.fit()
    base = leverage(v, p)
    for phase in (-0.04, 0.0):
        for width in (0.015, 0.035, 0.05, 0.08, 0.12):
            a = level(x[cut(x, phase, width)])
            q, cost = a.fit()
            yield phase, width, len(a.t), leverage(a, p) / base, q[-1], covariance(
                a, q
            )[0][-1], a.fit(D=-3.7)[1] - cost, a.fit(D=0)[1] - cost


def flexible(v, h=5, split=False, D=None):
    # Replace the Kepler velocity with an arbitrary band-limited periodic waveform.
    def make(z):
        return [53531.65, 41.477 + 0.001 * z[0], z[1] if D is None else D]

    # First-order removal of the monitor correction with the actual local mean spin.
    obs = v.project(v.y / (1 + v.v0))

    def design(z):
        w = waves(cycles(v.t, *make(z)), h)
        a = np.sinc(v.span[:, None] * np.arange(1, h + 1) / 41.48)
        m = w * np.c_[a, a] * v.freq[:, None] / 1460.0
        if split:
            m = np.c_[m * (v.src == 0)[:, None], m * (v.src == 1)[:, None]]
        return np.array([v.project(c) for c in m.T]).T

    def fn(z):
        X = design(z)
        return obs - X @ np.linalg.lstsq(X, obs, rcond=None)[0]

    r = least_squares(
        fn,
        [0.0, -1.7] if D is None else [0.0],
        jac=lambda z: jacobian(fn, z, [0.001] * len(z)),
        ftol=1.0e-8,
    )
    assert r.success
    X = design(r.x)
    b = np.linalg.lstsq(X, obs, rcond=None)[0]
    Z = jacobian(lambda z: obs - design(z) @ b, r.x, [0.001] * len(r.x))
    se = cluster(r.fun, np.c_[Z, -X], group(v.base, 166)[v.idx])[0][: len(r.x)]
    return make(r.x), se, r.fun @ r.fun


def spin_steps(a, p, correction=None, width=3.0, *, lag, limit=4.0):
    # Differential spin derivative in consecutive 3-day bins around the forecast flare.
    # Hold the physical dates and the pairs fixed. Only the velocity correction changes.
    t, f, s, span, v0, mission = a[:, :6].T
    tmid = 0.5 * (t[1:] + t[:-1])
    dt = np.diff(t)
    n = cycles(tmid - lag, *p)
    j = np.rint(n).astype(int)
    side = np.rint((n - j) * p[1] / width).astype(int)
    use = (dt <= limit) & (dt >= 0.5) & (np.abs(side) <= 2)
    y = f * (1 + speed(t, span, p if correction is None else correction)) / (1 + v0)
    a0 = np.c_[np.diff(f), np.diff(y)] / ((86400 * 1e-7) * dt[:, None])
    out = []
    for k in np.arange(-2, 3):
        mask = use & (side == k)
        vals = a0[mask]
        cluster_id = np.unique(j[mask], return_inverse=True)[1]
        u = vals.mean(axis=0)
        err = cluster((vals[:, 0] - u[0]), np.ones((len(vals), 1)), cluster_id)[0][0]
        err1 = cluster((vals[:, 1] - u[1]), np.ones((len(vals), 1)), cluster_id)[0][0]
        out.append([k * width, mask.sum(), len(set(cluster_id)), u[0], err, u[1], err1])
    return np.array(out)


def spin_clock(d, h=8):
    p = recurrence(d, h)[0]
    lag = d.compare(p, d.ref(p, h))[2]
    return np.array(p), lag


def spin_budget(x, r, sw):
    # Model sensitivity for the post hoc spin comparison. Period and phase bins from Swift alone.
    early = x[(x[:, 0] >= 54693) & (x[:, 0] <= 58575)]
    d = Days(sw[sw[:, 0] <= 59927])
    p, lag = spin_clock(d)
    for data in [early, r]:
        yield "base", spin_steps(data, p, lag=lag)
        for width in (2.5, 3.5, 4.0):
            yield f"width{width}", spin_steps(data, p, lag=lag, width=width)
        yield "short", spin_steps(data, p, lag=lag, limit=2.5)
        for h in [4, 6, 10, 14]:
            q, o = spin_clock(d, h)
            yield f"h{h}", spin_steps(data, q, lag=o)
        q, o = spin_clock(Days(sw))
        yield "all", spin_steps(data, q, lag=o)
        for off in [-0.5, -0.25, 0.25, 0.5]:
            q = p.copy()
            q[0] += off
            yield f"epoch{off}", spin_steps(data, p, q, lag=lag)
        for k, off in enumerate([3.7, 0.014, 1.4]):
            for s in [-1, 1]:
                q = np.r_[p, 368.3, 0.462, 310.4]
                q[3 + k] += off * s
                yield f"shape{k}.{s}", spin_steps(data, p, q, lag=lag)


def stream(train, test, p, h, correct=True, return_template=False):
    # Permit an arbitrary periodic spin response to the gas, integrated over each interval.
    def design(v):
        X = waves(cycles(v.t, *p), h)
        b = np.sinc(v.span[:, None] * np.arange(1, h + 1) / p[1])
        return np.stack([v.project(y) for y in (X * np.c_[b, b]).T], axis=1)

    def y(v):
        return v.resid(p) if correct else v.obs

    b = np.linalg.lstsq(design(train), y(train), rcond=None)[0]
    prediction = design(test) @ b
    if return_template:
        return prediction
    return np.bincount(test.idx, (y(test) - prediction) ** 2)


def held(x, r, sw, floor=0.25, clock=None):
    p, lag = spin_clock(Days(sw[sw[:, 0] <= 59927])) if clock is None else clock
    train = Pieces(x[x[:, 5] == 1, :6], floor=floor)
    v = Pieces(r[:, :6], floor=floor)
    return np.vstack(
        [
            scores(v, [GBM, p]),
            *[
                stream(train, v, p, h, update)
                for h in (3, 4, 5, 6, 8)
                for update in [False, True]
            ],
        ]
    )


def cross(x, r, sw):
    p, lag = spin_clock(Days(sw[sw[:, 0] <= 59927]))
    v = level(r)
    c = held(x, r, sw, clock=(p, lag))
    s = spin_steps(r, p, lag=lag)
    return np.r_[
        p[1:],
        lag,
        scale(v, p)[0],
        shifted(v, p)[0],
        c.sum(axis=1)[:2],
        (c[0] - c[1]).sum(),
        (c[6] - c[7]).sum(),
        s[1:4, 5],
        s[1, 3] - s[2, 3],
        s[1, 5] - s[2, 5],
    ]


def leave(x, r, sw, days=365.25):
    def tag(t):
        mid = 53531.65 + 41.48 * np.floor((t - 53531.65) / 41.48 + 0.5)
        return np.floor((mid - 53400) / days)

    a, b, c = [tag(z[:, 0]) for z in [x, r, sw]]
    vals = []
    for j in np.unique(np.r_[a[x[:, 5] == 1], b, c[sw[:, 0] <= 59927]]):
        vals.append(cross(x[a != j], r[b != j], sw[c != j]))
    return np.array(vals)
