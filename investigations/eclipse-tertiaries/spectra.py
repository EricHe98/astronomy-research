"""Retrospective Ca triplet test in transit spectra, conditional on the sky solution."""

import numpy as np
from geometry import delay

WAVE = 846.0 + np.arange(961) * 0.025
REST = [850.036, 854.444, 866.452]


def profiles(d, z, width=16.0, deg=6):
    t = np.array(d["time"])
    w = WAVE[d["ix"]]
    y, err = np.array(d["values"])
    # Project the measured absorption and each narrow template off a broad local profile.
    v = -(delay(t + 0.05, z) - delay(t - 0.05, z)) / 0.1 * 299792.458 / 86400 * 1.4 / 0.67
    grid = np.arange(-150, 151, 2)
    shift = grid[None, None, :] + np.array([1.0, 0.0, -1.0])[:, None, None] * v[None, :, None]
    vals = []
    for l in REST:
        a = (w / l - 1) * 299792.458
        sub = abs(a) < 360
        A = np.polynomial.legendre.legvander(a[sub] / 360, deg)
        wt = (err[:, sub] > 0) / np.maximum(err[:, sub], 0.04)
        Q = np.linalg.qr(wt[:, :, None] * A)[0]
        T = wt[None, :, :, None] * np.exp(
            -0.5 * ((a[sub][None, None, :, None] - shift[:, :, None, :]) / width) ** 2
        )
        T -= Q @ (Q.swapaxes(1, 2) @ T)
        y0 = (1.0 - y[:, sub]) * wt
        num = np.einsum("ijkp,jk->ijp", T, y0)
        den = np.einsum("ijkp,ijkp->ijp", T, T)
        vals.append([num, den, T])
    return vals, v, grid


def score(d, z, width=16.0, deg=6, n=4096):
    vals, v, grid = profiles(d, z, width, deg)
    U = sum(x[0] for x in vals)
    D = sum(x[1] for x in vals).sum(1)
    a = U.sum(1) / np.sqrt(D)
    j = np.argmax(a, axis=1)
    gain = a.max(1).clip(0) ** 2
    depth = U.sum(1) / D
    ix = j[0]
    rng = np.random.default_rng(245)
    signs = rng.choice([-1, 1], (n, len(v)))
    null = signs @ U[0] / np.sqrt(D[0])
    lim = np.quantile(null.max(1), 0.99)
    # Real residuals with visit flips, narrow absorption added at random systemic velocities.
    jj = rng.integers(10, len(grid) - 10, n)
    # The full cross-correlation matrix is small. Inject a non-Gaussian doublet with varying depth.
    source = 0.0
    for k, (_, _, T) in enumerate(vals):
        inj = (0.6 * T[0, :, :, 2:] + 0.4 * T[0, :, :, :-2]) * [0.60, 1.15, 1.0][k]
        source += np.einsum("jkp,jkq->pq", inj, T[0])
    base = source[jj - 1] / np.sqrt(D[0])

    def rec(dep):
        a = null + base * dep
        return np.mean((a.max(1) > lim) & (np.abs(a.argmax(1) - jj) <= 8))

    pieces = [u[0, :, ix].sum() / np.sqrt(b[0, :, ix].sum()) for u, b, _ in vals]
    return [
        grid[j],
        np.sqrt(gain),
        depth[0, ix],
        pieces,
        np.sum(null.max(1) >= a[0, ix]),
        lim,
        [rec(r) for r in [0.02, 0.04, 0.06]],
        np.ptp(v),
    ]
