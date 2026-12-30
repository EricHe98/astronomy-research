"""Sufficient statistics for a moving stellar spectrum and a free fixed spectrum."""

import numpy as np
from scipy.optimize import minimize
from spectra import phase

VEL = np.arange(-140.0, 141.0, 2.0)
SPEED = np.arange(-70.0, 71.0, 2.0)
GAMMA = np.arange(-60.0, 61.0, 2.0)


def peak(v, y):
    j = np.argmax(y)
    if j == 0 or j == len(y) - 1:
        return v[j]
    a, b, c = y[j - 1 : j + 2]
    return v[j] + 0.5 * (v[1] - v[0]) * (a - c) / (a + c - 2 * b)


def signal(b, dp=0, period=None):
    if period is None:
        x = phase(b)
    else:
        x = (b - np.mean(b)) / period + np.mean(phase(b))
    return -np.sin(2 * np.pi * (x + dp))


def interp(v):
    z = (v - VEL[0]) / (VEL[1] - VEL[0])
    i = np.clip(z.astype(int), 0, len(VEL) - 2)
    return i, z - i


def strength(pack, v, idx=None):
    # n is data-template dot product per visit, g the Gram matrix of shifted templates.
    # Remove the common spectrum from BOTH. This matters especially at small K.
    n, g, w = pack
    if idx is not None:
        n, w = n[idx], w[idx]
    i, r = interp(v)
    if not w.sum():
        return np.zeros(v.shape[:-1]), np.zeros(v.shape[:-1])
    weight = w / w.sum()
    row = np.arange(len(w))
    z = (1 - r) * n[row, i] + r * n[row, i + 1]
    mu = weight @ n
    numer = np.sum((z - ((1 - r) * mu[i] + r * mu[i + 1])) * w, axis=-1)
    diag = (
        (1 - r) ** 2 * g[i, i] + 2 * r * (1 - r) * g[i, i + 1] + r * r * g[i + 1, i + 1]
    )
    # Off-diagonal terms evaluate the same linear interpolation at both velocities.
    a = i[..., None]
    b = i[..., None, :]
    s = r[..., None]
    t = r[..., None, :]
    gram = (1 - s) * ((1 - t) * g[a, b] + t * g[a, b + 1]) + s * (
        (1 - t) * g[a + 1, b] + t * g[a + 1, b + 1]
    )
    den = (diag @ w) - (weight @ gram) @ w
    valid = (den > 1e-8) & (np.max(abs(v), axis=-1) <= VEL[-1])
    return np.where(valid, numer / np.sqrt(np.maximum(den, 1e-8)), 0), np.where(
        valid, numer / np.maximum(den, 1e-8), 0
    )


def profile(packs, v, idx=None):
    stats = np.array([strength(p, v, idx) for p in packs])
    z, f = stats[:, 0], stats[:, 1]
    d = np.divide(z, f, out=np.zeros_like(z), where=f != 0)
    wt = np.maximum(d, 0)
    n = np.sum(z * wt, axis=0)
    w = np.maximum(np.sum(wt**2, axis=0), 1e-12)
    return n / np.sqrt(w), n / w


def fit(packs, u, idx=None, speed=SPEED, gamma=GAMMA, refine=True):
    if idx is not None:
        u = u[idx]
    v = gamma[None, :, None] + speed[:, None, None] * u
    z, _ = profile(packs, v, idx)
    k, j = np.unravel_index(z.argmax(), z.shape)
    start = [speed[k], gamma[j]]

    def score(p):
        return profile(packs, p[1] + p[0] * u, idx)

    if refine:
        r = minimize(
            lambda a: -score(a)[0],
            start,
            method="Nelder-Mead",
            bounds=[(speed.min(), speed.max()), (gamma.min(), gamma.max())],
            options={"xatol": 1e-5},
        )
        if r.success:
            start = r.x
    return np.array([*start, *score(start)])


def shuffle(packs, u, speed, seed=4406, n=1999, blocks=None):
    # Each reassignment reuses exactly the same set of Doppler shifts.
    # Compute the projection loss through the permuted weights, never by
    # shuffling precomputed correlation scores alone.
    rng = np.random.default_rng(seed)
    count = len(u)
    ids = np.arange(count)
    orders = np.tile(ids, (n + 1, 1))
    if blocks is None:
        blocks = np.zeros(count)
    for key in np.unique(blocks):
        use = ids[blocks == key]
        orders[1:, use] = np.array([rng.permutation(use) for _ in range(n)])
    return reassign(packs, u, speed, orders)


def reassign(packs, u, speed, orders):
    n, count = orders.shape[0] - 1, len(u)
    ids = np.arange(count)
    inverse = orders.argsort(axis=1)
    i, r = interp(GAMMA[:, None] + speed * u[None, :])
    numer = den = 0
    for mat, g, w in packs:
        y = (mat - np.average(mat, axis=0, weights=w)) * w[:, None]
        # t is [epoch, gamma, phase]. Extract the assigned rows.
        t = y[:, i] * (1 - r) + y[:, i + 1] * r
        numer = numer + sum(t[j].T[orders[:, j]] for j in ids)
        a = i[:, :, None]
        b = i[:, None, :]
        s = r[:, :, None]
        q = r[:, None, :]
        gram = (1 - s) * ((1 - q) * g[a, b] + q * g[a, b + 1]) + s * (
            (1 - q) * g[a + 1, b] + q * g[a + 1, b + 1]
        )
        perm = w[inverse]
        den = (
            den
            + perm @ np.diagonal(gram, axis1=1, axis2=2).T
            - (perm[:, :, None] * perm[:, None, :]).reshape(n + 1, -1)
            @ gram.reshape(len(GAMMA), -1).T
            / w.sum()
        )
    scores = np.max(numer / np.sqrt(den), axis=1)
    assert np.allclose(
        scores[0], profile(packs, GAMMA[:, None] + speed * u[orders[0]])[0].max()
    )
    return scores
