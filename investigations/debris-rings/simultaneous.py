"""Retrospective simultaneity test after fitting the recurring shapes."""

import numpy as np
from ground import P, between
from search import base, waves


def match(d, times, shift=0):
    """Build simultaneous TESS readings, B profile and combined A,C profile.
    shift is an optional integer number of B cycles for a neighboring-time check.
    """
    t, y, n = d.T
    x = np.column_stack(
        [waves(t, 24 / P[1], 6), waves(t, 24 / P[0]), waves(t, 24 / P[2]), base(t)]
    )
    c = np.linalg.lstsq(x * np.sqrt(n)[:, None], y * np.sqrt(n), rcond=None)[0]
    light = y - x[:, 24:] @ c[24:]
    series = np.column_stack([light, x[:, :12] @ c[:12], x[:, 12:24] @ c[12:24]])
    weights = (abs(times[:, None] + shift * P[1] / 24 - t[None, :]) <= 15 / 1440) * n
    good = (weights > 0).sum(1) >= 2
    result = np.full((len(times), 3), np.nan)
    result[good] = (weights[good] @ series) / weights[good].sum(1)[:, None]
    return result


def pair(rows, y, d, s, shift=0):
    t, n, b = rows.T[:3]
    ok = between(t, s) & np.isfinite(y)
    z = match(d, t[ok], shift)
    m = np.isfinite(z[:, 0])
    return np.column_stack([n[ok][m], b[ok][m], y[ok][m], z[m]])


def compare(p, other=True, draws=0):
    night, band, y, t, x, extra = p.T
    X = (band[:, None] == np.unique(band)[None, :]).astype(float)
    X = np.column_stack([X, x, extra] if other else [X, x])
    # Project out the same columns, refitting the baseline and scale on
    # each series without assuming that their response factors are equal.
    H = np.eye(len(p)) - X @ np.linalg.pinv(X)
    a, b = H @ t, H @ y

    def corr(z):
        return (a @ z) / (np.linalg.norm(a) * np.linalg.norm(z, axis=0))

    r = corr(b)
    if not draws:
        return r
    rng = np.random.default_rng(5290 + int(night.min()))
    _, idx = np.unique(night, return_inverse=True)
    signs = rng.choice([-1.0, 1.0], (max(idx) + 1, draws))
    null = corr(H @ (b[:, None] * signs[idx]))
    return r, null


def summarize(rows, y, data, other=True, shift=0):
    pairs = [pair(rows, y, d, s, shift) for d, s in zip(data, (108, 109))]
    groups = [np.unique(p[:, 0]) for p in pairs]
    results = [compare(q, other, 8192) for q in pairs]
    r = np.array([z[0] for z in results])
    noise = np.mean([z[1] for z in results], axis=0)
    jack = []
    for i, (q, g) in enumerate(zip(pairs, groups)):
        for night in g:
            jack.append(0.5 * (compare(q[q[:, 0] != night], other) + r[1 - i]))
    return np.array(
        [
            *[len(q) for q in pairs],
            *[len(g) for g in groups],
            *r,
            r.mean(),
            (noise >= r.mean() - 1e-10).sum(),
            min(jack),
            max(jack),
        ]
    )
