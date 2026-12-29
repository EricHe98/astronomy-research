"""Retrospective test of a common arrival-time drift in both kinds of eclipse."""

import numpy as np
from compare import fit

YR = 365.25
DV = 2 * 299792458 / (YR * 86400.0)


def curvature(
    K,
    T,
    P,
    mask="both",
    robust=True,
    step=False,
    drift=False,
    freemass=True,
    return_data=False,
):
    y = np.r_[K.y - K.pull(P[1]), T.y - T.pull(P[1])]
    k = np.r_[K.k, T.k]
    e = np.r_[K.e, T.e]
    x = (np.r_[K.t, T.t] - 5550.0) / YR
    new = np.arange(len(y)) >= len(K.y)
    g = np.r_[K.group, T.group + 100]
    ma = np.r_[K.pull(P[2] - P[1]), T.pull(P[2] - P[1])]
    e = np.hypot(e, new * 25.0)
    X = [1.0 - k, k, x]
    if step:
        X.append(new.astype(float))
    if drift:
        X.append((2 * k - 1) * x)
    if not freemass:
        y -= ma
    else:
        X.append(ma)
    X = np.column_stack([*X, x * x])
    if mask != "both":
        m = k == int(mask)
        X = X[m, 1:]
        X[:, 0] = 1.0
        y, e, g = y[m], e[m], g[m]

    def solve(X, y, e):
        w = e
        for _ in range(12 if robust else 1):
            b = fit(X, y, w)
            z = (y - X @ b) / e
            w = e * (1 + (z / 2.5) ** 2) ** 0.25
        cost = (12.5 * (np.sqrt(1 + (z / 2.5) ** 2) - 1) if robust else z * z).sum()
        return (
            b,
            cost,
            np.linalg.inv((X / w[:, None]).T @ (X / w[:, None]))[-1, -1] ** 0.5,
        )

    b, s, sig = solve(X, y, e)
    null = solve(X[:, :-1], y, e)[1]
    if return_data:
        return X, y, e, g, b
    dels = []
    for ind in [g < 100, g >= 100]:
        dr = []
        for v in np.unique(g[ind]):
            h = g != v
            dr.append(solve(X[h], y[h], e[h])[0][-1])
        dels.append(np.std(dr) * np.sqrt(len(dr) - 1))
    return b, s, null - s, sig, np.hypot(*dels)
