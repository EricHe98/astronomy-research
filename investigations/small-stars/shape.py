"""Eclipse geometry sensitivities, including integration and third light."""

import numpy as np
from scipy.optimize import least_squares
from obtain import stars
from lines import TARGET

P = stars().loc[TARGET].period
X, W = np.polynomial.legendre.leggauss(24)


def hidden(d, k, u, v):
    # Integrate the occulted fraction in the eclipsed star's own radius.
    # Full rings have an analytic integral, partial rings use quadrature.
    b = np.clip(k - d, 0, 1) ** 2
    full = (
        (1 - u - v) * b
        + 2 * (u + 2 * v) / 3 * (1 - (1 - b) ** 1.5)
        - v * (b - b * b / 2)
    )
    lo = np.minimum(abs(d - k), 1)
    hi = np.minimum(d + k, 1)
    r = (lo[:, None] * (1 - X) + hi[:, None] * (1 + X)) / 2
    a = np.arccos(
        np.clip(
            (r * r + d[:, None] ** 2 - k * k) / (2 * r * np.maximum(d[:, None], 1e-9)),
            -1,
            1,
        )
    )
    m = 1 - np.sqrt(np.maximum(0, 1 - r * r))
    part = (hi - lo) * ((a * r * (1 - u * m - v * m * m)) @ W) / np.pi
    return (full + part) / (1 - u / 3 - v / 6)


def light(params, x, secondary, duration):
    r, k, b, u, v, c, f, dt, ds = params
    t = (
        x[:, None] + np.linspace(-4, 4, 9) * duration / 9 - (ds if secondary else dt)
    ).ravel()
    angle = 2 * np.pi * t / (24 * P)
    d = np.hypot(np.sin(angle) / r, b * np.cos(angle))
    loss = (
        f * hidden(d / k, 1 / k, 0.55, 0.18)
        if secondary
        else (1 - c - f) * hidden(d, k, u, v)
    )
    return loss.reshape(-1, 9).mean(1)


def fold(data, col=3, width=0.075):
    a = data.astype(float)
    result = []
    for j in [0, 1]:
        v = a[(a[:, 1] % 2 == j) & (abs(a[:, 2]) < 3.7)]
        ix = np.floor(v[:, 2] / width).astype(int)
        result.append(
            np.array(
                [
                    [np.mean(z[:, 2]), np.median(z[:, col]), np.std(z[:, col]), len(z)]
                    for i in np.unique(ix)
                    if len(z := v[ix == i]) >= 2
                ]
            )
        )
    return result


def fit(data, dt=0.4904, third=None, v=0.22, col=3):
    pts = fold(data, col)

    def unpack(w):
        return np.r_[w[:4], v, third if third is not None else w[7], w[4:7]]

    def res(w):
        return (
            np.hstack(
                [light(unpack(w), a[:, 0], j, dt) - a[:, 1] for j, a in enumerate(pts)]
            )
            * 1e4
        )

    x = [0.1115, 0.330, 0.34, 0.32, 0.0107, 0.0, 0.0, 0.05]
    l = [0.085, 0.25, 0.005, 0.04, 0.005, -1.5, -1.5, 0.0]
    h = [0.13, 0.46, 0.6, 0.76, 0.025, 1.5, 1.5, 0.35]
    size = 8 if third is None else 7
    q = least_squares(res, x[:size], bounds=(l[:size], h[:size]), ftol=1e-7)
    assert q.success
    w = unpack(q.x)
    return w, np.sqrt(np.mean(q.fun**2)) * 100


def sweep(d):
    a = d["near"]
    for label, dat, exp in [
        ("K", a[a[:, 0] < 0], 0.4904),
        ("short", d["short"], 0.01635),
        ("SPOC", a[a[:, 0] > 100], 2 / 60),
        ("QLP", a[(a[:, 0] >= 74) & (a[:, 0] < 100)], 1 / 18),
    ]:
        for c in [None, 0, 0.05, 0.10, 0.15, 0.2]:
            w, r = fit(dat, exp, c)
            print(label, c, w.round(5), round(r), flush=True)
