"""Known eclipses and decaying clocks injected into a separate accreting pulsar."""

import numpy as np
from velocity import GBM, Pieces, window, speed


def simulate(control):
    t, y, s, span = control.T
    # retain actual Vela spin noise and uncertainty in microhertz; change the carrier frequency
    a = window(t, 1460.0 + y - np.median(y), span, s)
    for dt in (-1.0, 0.0, 1.0):
        test = (53531.65 + dt, 41.472, -3.7)
        x = a.copy()
        d = speed(t, span, test)
        x[:, 1] *= (1 + a[:, 4]) / (1 + d)
        yield dt, Pieces(x).fit(GBM, -3.7)
    for val in [0.0, -1.98, -3.7]:
        test = (53531.65, 41.472, val)
        x = a.copy()
        d = speed(t, span, test)
        x[:, 1] *= (1 + a[:, 4]) / (1 + d)
        yield val, Pieces(x).fit()


def score_null(control, n=4096):
    # Local score for curvature about the monitor clock, projecting out epoch and period.
    t, y, s, span = control.T
    a = window(t, 1460.0 + y - np.median(y), span, s)
    v = Pieces(a)
    A = np.array(GBM)
    G = []
    for d in np.diag([0.01, 0.0001, 0.01]):
        G.append((v.template(A + d) - v.template(A - d)) / (2 * d.max()))
    q = np.linalg.qr(np.array(G[:2]).T)[0]
    g = G[2] - q @ (q.T @ G[2])
    block = np.floor((v.t - 54600) / 160)
    _, idx = np.unique(block, return_inverse=True)
    hits = np.bincount(idx, g * v.obs)
    zero = np.random.default_rng(705).choice([-1, 1], (n, len(hits))) @ hits / (g @ g)
    cut = np.quantile(abs(zero[: n // 2]), 0.99)
    return (
        g @ v.obs / (g @ g),
        np.std(zero),
        cut,
        np.array([np.sum(abs(zero[n // 2 :] + k) > cut) for k in (0, 1.72, 3.7)]),
    )
