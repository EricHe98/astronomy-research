"""Predictive contrasts and tests on whole observing blocks."""

from wavefit import (
    np,
    ROOT,
    TWOPI,
    CAMPAIGN,
    BLOCKS,
    load,
    orbit,
    slow,
    phase,
    wrap,
    block,
    summary,
    solve,
    dial,
    rotate,
    timing_x,
    predictions,
    trainshape,
    costs,
)
from itertools import permutations, product


def center(y):
    return y - np.array([y[CAMPAIGN == k].mean(0) for k in CAMPAIGN])


def compare(co, x, seed=44013):
    y = dial(co)
    P = predictions(co, x)
    sq = np.mean(wrap(P - y) ** 2, axis=2)

    def gain(q, sel):
        train = sel[sel < 8]
        test = sel[sel >= 8]
        d = y - q[..., None]
        e = wrap(d[..., test, :] - wrap(d[..., train, :]).mean(-2, keepdims=True))
        return np.mean(e**2, axis=(-1, -2))

    allidx = np.arange(len(y))
    zero = np.zeros_like(x)
    jack = [gain(zero, k) - gain(x, k) for k in (np.delete(allidx, i) for i in allidx)]
    rng = np.random.default_rng(seed)
    shifts = rng.permuted(np.tile(x, (32768, 1)), axis=1)
    tail = np.sum(gain(shifts, allidx) <= gain(x, allidx) + 1.0e-14)
    # Exact small-group enumeration, including identity.
    w = center(y).mean(1)
    v = center(x)
    pieces = [
        np.array(list(permutations(v[CAMPAIGN == c]))) @ w[CAMPAIGN == c]
        for c in range(4)
    ]
    samples = np.array(list(product(*pieces))).sum(1)
    close = (samples >= v @ w - 1.0e-14).sum()
    return sq, np.array(jack), tail, (v @ w / (v @ v), close, len(samples))


def groupshape(groups, x):
    wave = []
    for k in range(4):
        parts = []
        for i, q in enumerate(groups):
            if CAMPAIGN[i] == k:
                # row vector rephasing of the real two-quadrature design
                from wavefit import column, vec

                z = np.array([vec(column(r) * rotate(x[i])) for r in np.eye(8)]).T
                parts.append(np.c_[q[:, :-1] @ z, q[:, -1]])
        wave.append(solve(np.vstack(parts)))
    return np.array(wave)


def quadratures(data, rows, x):
    # Direct check of changing quadrature heights, after subtracting the
    # ordinary orbit and low-frequency trends. No sideband fit to these means.
    sums = np.zeros((4, 2, 2))
    n = np.zeros_like(sums)
    for s, (t, f, c) in data.items():
        i = block(s)
        k = CAMPAIGN[i]
        y = rows[s][2]
        for j, p in enumerate([-0.25, 0.25]):
            for h, q in enumerate([0.25, 0.75]):
                inside = (abs(wrap(slow(t) - x[i] - p)) <= 0.125) & (
                    abs(wrap(orbit(t) - q)) <= 0.06
                )
                sums[k, j, h] += y[inside].sum()
                n[k, j, h] += inside.sum()
    return (sums / n)[:, :, 0] - (sums / n)[:, :, 1], n


def evaluate(data, x, **kw):
    rows, groups, co = summary(data, **kw)
    M = trainshape(rows, groups, x)
    err = costs(groups, x, M)
    return (
        co,
        groupshape(groups, x),
        np.array([err[CAMPAIGN == k].mean(0) for k in range(4)]),
        quadratures(data, rows, x)[0],
    )
