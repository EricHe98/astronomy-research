"""Pre-specified signed broadening, free-axis check and time split."""

import numpy as np
from shape import inverse, runs, direction


def split(x):
    g = runs(x)
    return g < (g[-1] + 1) * 2 // 3


def arrays(x, pa, ref, extras=None):
    a = np.deg2rad(2 * (x.pa.values - pa))
    c, s = np.cos(a), np.sin(a)
    u = inverse(x, ref)
    B = np.c_[np.ones(len(u)), u, c, s]
    if extras is not None:
        B = np.c_[B, extras]
    return B, np.c_[u * c, u * s], x.res.values, runs(x)


def solve(x, pa, ref, extras=None, flips=0, seed=81179):
    B, D, y, g = arrays(x, pa, ref, extras)
    # All crossings equally weighted. Standard error at the level of a run.
    X = np.c_[B, D[:, 0]]
    if g[-1] < 5 or np.linalg.matrix_rank(X) < np.linalg.matrix_rank(B) + 1:
        raise ValueError("Insufficient independent scan coverage")
    r = y - B @ (np.linalg.pinv(B) @ y)
    d = D - B @ (np.linalg.pinv(B) @ D)
    w = d[:, 0] / (d[:, 0] @ d[:, 0])
    b = w @ y
    f = np.linalg.lstsq(d, r, rcond=None)[0]
    n = g[-1] + 1
    jk = np.array(
        [np.linalg.lstsq(X[g != k], y[g != k], rcond=None)[0][-1] for k in range(n)]
    )
    se = jk.std() * np.sqrt(n - 1)
    ans = dict(
        N=len(x),
        groups=n,
        b=b,
        se=se,
        z=b / se,
        lo=jk.min(),
        hi=jk.max(),
        axis=(pa + direction(f) / 2) % 180,
        amp=np.linalg.norm(f),
        rms=np.sqrt(np.mean((r - d[:, 0] * b) ** 2)),
        neff=1 / np.sum(np.bincount(g, d[:, 0] * w) ** 2),
    )
    if flips:
        # Hold the restricted nuisance projection fixed and flip a whole run.
        null = np.bincount(g, w * r)
        sim = (
            2 * np.random.default_rng(seed).integers(2, size=(flips, n), dtype=np.int8)
            - 1
        ) @ null
        ans["hits"] = int(np.sum(sim >= b - 1e-12))
        ans["p"] = (ans["hits"] + 1) / (flips + 1)
    return ans


def test(x, pa, flips=8192):
    early = split(x)
    ref = np.percentile(x.mag[early], 10)
    fits = [
        solve(h, pa, ref, flips=0 if k < 2 else flips)
        for k, h in enumerate([x[early], x[~early], x])
    ]
    return ref, *fits


def gate(fits, pa):
    _, t, v, f = fits
    return bool(
        t["b"] > 0
        and v["b"] > 0
        and f["z"] >= 3
        and f["lo"] > 0
        and f["p"] < 0.025
        and abs((f["axis"] - pa + 90) % 180 - 90) <= 25
    )
