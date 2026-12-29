"""Search-aware timing checks. Every trial uses the observed seasons and cadence."""

import numpy as np
from forecast import design, fit, kernel, season
from period import scan, series


def bank(d, periods, h, scale):
    t = d.mjd.to_numpy()
    L = np.linalg.cholesky(kernel(t, d.sigma, 35 * scale, 30 * scale))
    w = np.linalg.inv(L)
    a = 2 * np.pi * (t[None, :] - 58000) / periods[:, None]
    X = np.stack(
        [np.ones_like(a)] + [f(j * a) for j in range(1, h + 1) for f in (np.cos, np.sin)], axis=-1
    )
    Q = np.linalg.qr(w @ X, mode="reduced")[0]
    return Q.transpose(0, 2, 1).reshape(-1, len(d)) @ w, L


def improve(d, periods, h, scale, method, seed, n, start_bit):
    rng = np.random.default_rng(seed)
    g, blocks = np.unique(season(d.mjd), return_inverse=True)
    M, L = bank(d, periods, h, scale)
    p = method[0]
    bb = fit(d, p, h, 35 * scale, 30 * scale)[0]
    X = design(d.mjd, p, h)
    if method[1] == "blocks":
        # Flip whole years of observed residuals about the fitted null.
        # Conservative stress test, not an exact randomisation under fitted means.
        pattern = X @ bb
        res = d.value.to_numpy() - pattern
        idx = np.arange(n)[None, :] >> (np.arange(len(g))[:, None] + start_bit)
        signs = 1.0 - 2.0 * (idx & 1)
        draws = pattern[:, None] + res[:, None] * signs[blocks]
    else:
        delta = rng.normal(size=(len(g), n)) * method[1]
        theta = 2 * np.pi * ((d.mjd.to_numpy()[:, None] - 58000) / p + delta[blocks])
        draws = bb[0] + L @ rng.normal(size=(len(d), n))
        for j in range(1, h + 1):
            draws += bb[2 * j - 1] * np.cos(theta * j) + bb[2 * j] * np.sin(theta * j)
    # First column is the actual statistic on the identical frequency grid.
    z = M @ np.column_stack([d.value.to_numpy(), draws])
    return np.sum(z.reshape(len(periods), 2 * h + 1, n + 1) ** 2, axis=1)


def simulations(early, late, n=2048):
    periods = 1 / np.linspace(1 / 1000, 1 / 200, 2001)
    tests = {}
    seed = 89654
    for h, scale in [(1, 1), (2, 1), (1, 2), (2, 2)]:
        p = scan(series(early, late), h, 35 * scale, 30 * scale, True)["p"]
        choices = [(p, 0.0)]
        if scale == 1:
            choices.extend(
                [(459.0, 0.0), (502.0, 0.0), (365.25, 0.0), (p, "blocks"), (p, 0.1), (p, 0.2)]
            )
        for j, method in enumerate(choices):
            label = str((h, scale, j))
            n1 = len(set(season(early.mjd)))
            n2 = len(set(season(late.mjd)))
            count = 2 ** (n1 + n2) if method[1] == "blocks" else n
            a = improve(early, periods, h, scale, method, seed, count, 0)
            b = improve(late, periods, h, scale, method, seed + 1, count, n1)
            seed += 2
            gap = a.max(axis=0) + b.max(axis=0) - (a + b).max(axis=0)
            best = periods[np.argmax(b[:, 1:], axis=0)]
            tests[label] = dict(
                h=h,
                scale=scale,
                period=method[0],
                jitter=method[1],
                observed=gap[0],
                trials=count,
                ge=int(np.sum(gap[1:] >= gap[0] - 1.0e-8)),
                near_year=int(np.sum(abs(best - 365.25) < 20)),
                within20=int(np.sum(abs(best - method[0]) < 20)),
                null95=np.percentile(gap[1:], 95),
            )
    return tests
