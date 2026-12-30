"""Keplerian velocity projections and double-lined peak measurements."""

import numpy as np
from scipy.optimize import minimize


def projected(t, star, flip=1):
    e = np.hypot(star.esw, star.ecw)
    w = np.arctan2(star.esw, star.ecw) + (flip == -1) * np.pi
    nu = np.pi / 2 - w
    E = np.arctan2(np.sqrt(1 - e**2) * np.sin(nu), np.cos(nu) + e)
    M = (
        E
        - e * np.sin(E)
        + 2 * np.pi * (np.asarray(t) - 2454833 - star.epoch) / star.period
    )
    E = M.copy()
    for _ in range(15):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = np.arctan2(np.sqrt(1 - e**2) * np.sin(E), np.cos(E) - e)
    return np.cos(nu + w) + e * np.cos(w)


def amps(m1, m2, s):
    k = (
        (2 * np.pi * 1.3271244e11 * (m1 + m2) / (86400 * s.period)) ** (1 / 3)
        * np.sin(s.inc_rad)
        / np.sqrt(1 - s.esw**2 - s.ecw**2)
    )
    return np.array([m2, m1]) * k / (m1 + m2)


def interp(a, v):
    v = np.asarray(v)
    z = v + (a.shape[-1] - 1) / 2
    j = np.clip(z.astype(int), 0, a.shape[-1] - 2)
    r = np.arange(len(a))
    return np.where(
        (z >= 0) & (z <= a.shape[-1] - 1),
        a[r, j] + (z - j) * (a[r, j + 1] - a[r, j]),
        0,
    )


def centered(c, fraction=1.0):
    a = c - fraction * c.mean(axis=0)
    a -= np.median(a, axis=1, keepdims=True)
    return a / (
        np.median(abs(a - np.median(a, axis=1, keepdims=True)), axis=1, keepdims=True)
        + 1e-9
    )


def twolines(c, u, fraction=0.4):
    # Locate each signed peak, requiring a shared systemic velocity.
    a = centered(c, fraction)
    g = np.arange(-110, 111, 2.0)
    k = np.arange(10, 161, 2.0)

    def grid(x):
        v = g[:, None, None] + k[None, :, None] * x
        return interp(a, v).sum(-1)

    p, m = grid(u), grid(-u)
    i = np.argmax(p.max(-1) + m.max(-1))
    r = g[i], k[np.argmax(p[i])], k[np.argmax(m[i])]

    def cost(v):
        return -np.sum(interp(a, v[0] + v[1] * u) + interp(a, v[0] - v[2] * u))

    fit = minimize(
        cost, r, method="Powell", bounds=[(x - 4, x + 4) for x in r], tol=1e-6
    )
    return np.r_[fit.x, -fit.fun]


def primary(c, u):
    a = centered(c)
    g = np.arange(-115, 116, 2.0)
    k = np.arange(8, 151, 2.0)
    p = interp(a, g[:, None, None] + k[None, :, None] * u).sum(-1)
    i, j = np.unravel_index(p.argmax(), p.shape)

    def cost(r):
        return -interp(a, r[0] + r[1] * u).sum()

    f = minimize(
        cost,
        [g[i], k[j]],
        bounds=[(g[i] - 4, g[i] + 4), (k[j] - 4, k[j] + 4)],
        method="Powell",
        tol=1e-6,
    )
    gg, kk = f.x
    # Look for stationary light, avoiding the moving peak.
    h = np.arange(-140.0, 141.0)
    mask = abs(h[:, None] - (gg + kk * u)) > 25
    p = interp(centered(c, 0), h[:, None] + np.zeros(len(u)))
    value = (p * mask).sum(-1) / np.sqrt(np.maximum(mask.sum(-1), 1))
    cc = h[np.argmax(value)]
    return np.array([gg, kk, cc])


KGRID = np.arange(20.0, 181.0)


def row_scores(c, g, u, k=KGRID):
    # c[0] is the residual dot product and c[1] its line power.
    # Sum over detectors before calling. Output rows can be reassigned.
    values = np.array([interp(x, g - np.asarray(k)[:, None] * u) for x in c])
    return values


def strength(z):
    n, d = z
    return n / np.sqrt(np.maximum(d, 1e-10))


def search(c, g, u, k=KGRID):
    z = row_scores(c, g, u, k).sum(-1)
    s = strength(z)
    i = np.argmax(s)
    return np.array([k[i], s[i], z[0, i] / max(z[1, i], 1e-10)])


def shuffled(c, g, u, k=KGRID, n=1999, seed=52061, exact=False):
    import itertools

    size = len(u)
    if exact:
        ind = np.array(list(itertools.permutations(range(size))))
    else:
        ind = np.vstack(
            [
                np.arange(size),
                np.random.default_rng(seed).random((n, size)).argsort(axis=1),
            ]
        )
    # Evaluate each trial period-amplitude track on the observed velocity grid once.
    j = np.arange(size)
    v = g - k[:, None, None] * np.array(u)[None, :, None] + np.zeros(size)
    bank = np.array([interp(x, v) for x in c])

    def batch(ix):
        return strength(bank[:, :, ix, j].sum(axis=-1)).max(axis=0)

    scores = np.concatenate([batch(ind[l : l + 160]) for l in range(0, len(ind), 160)])
    assert abs(scores[0] - search(c, g, u, k)[1]) < 1e-5
    return scores
