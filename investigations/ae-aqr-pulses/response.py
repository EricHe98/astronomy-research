"""AE Aquarii, paired FOS light. All regressions are linear in the signed quadratures."""

from pulse import (
    timing,
    harmonics,
    center,
    stats,
    fit,
    jack,
    amp,
    vectors,
    projection,
    DAY,
)
import numpy as np


def years(d):
    return [d[d[:, 1] < 8], d[d[:, 1] >= 8]]


def blockprep(d, width=300, c=2):
    t, g, y = d[:, 0], d[:, 1], d[:, c]
    _, g = np.unique(g, return_inverse=True)
    b = np.zeros(len(y), int)
    for j in np.unique(g):
        k = g == j
        dur = (t[k][-1] - t[k][0]) * DAY + 2.58
        b[k] = 10000 * j + np.floor(
            np.arange(k.sum()) * max(1, round(dur / width)) / k.sum()
        ).astype(int)
    b = np.unique(b, return_inverse=True)[1]
    h = harmonics(timing(t))
    r = center(t, b, y)
    x = center(t, b, h)
    # Remove both free sinusoids before estimating each local mean.
    a = fit(stats(x, r, b))[0]
    f = np.bincount(b, y - (h * a[b]).sum(1)) / np.bincount(b)
    return t, g, b, x, r, f[b]


def design(
    d, width=300, ind=False, within=False, mask=None, orbits=False, predictor=None
):
    t, g, b, x, r, f = blockprep(d, width)
    *_, ro, fo = blockprep(d, width, -1)
    independent = blockprep(d, width, predictor)[-1] if predictor else None
    if mask is not None:
        assert predictor is None
        # Remove complete time bins. No trends or flux levels span the boundary.
        if mask == "top":
            keep = f < np.percentile(f, 90)
        elif mask == "spikes":
            keep = (np.bincount(b, abs(r) > 1.5) == 0)[b]
        else:
            raise ValueError(mask)
        t, g, b, x, r, f, ro, fo = [v[keep] for v in (t, g, b, x, r, f, ro, fo)]
    if orbits:
        g = np.cumsum(np.r_[False, np.diff(t) * DAY > 2000])
    g = np.unique(g, return_inverse=True)[1]
    xf = independent if predictor else (fo if ind else f)

    def ag(a):
        return np.bincount(g, a)[g] / np.bincount(g)[g] if within else np.mean(a)

    z = xf - ag(xf)
    scale = np.dot(z, fo - ag(fo)) / np.dot(z, f - ag(f))
    z = z * np.dot(z, f - ag(f)) / np.dot(z, z)
    X = np.c_[x, x * z[:, None]]
    # Recompute intensity conversion when leaving out each sequence.
    rel = [1.0]
    for j in np.unique(g):
        k = g != j
        if within:
            zz = z[k]
            a = (fo - ag(fo))[k]
            bb = (f - ag(f))[k]
        else:
            zz = z[k] - z[k].mean()
            a = fo[k]
            bb = f[k]
        rel.append(np.dot(zz, a) / np.dot(zz, bb) / scale)
    return t, g, b, X, r, ro / scale, z, scale, np.array(rel), f, fo


def restrict(C, phase):
    # Under equal in-phase response, leave the other 7 coefficients free.
    H = C.sum(0)
    mat = H[:-1, :-1]
    signs = 1 - 2 * ((np.arange(2 ** len(C))[:, None] >> np.arange(len(C))) & 1)
    scores = []
    for j in range(2):
        row = np.r_[np.zeros(len(mat) - 4 + 2 * j), phase[j], np.zeros(2 - 2 * j)]
        direction = np.linalg.solve(mat, row)
        h = fit(H)[0]
        restricted = h - direction * (h @ row) / (direction @ row)
        sc = (C[:, :-1, -1] - C[:, :-1, :-1] @ restricted) @ direction
        scores.append(signs @ sc)
    return np.array(scores).T


def paired(d, rotate=False, within=False, orient=None, **kw):
    t, g, b, X, r, v, z, scale, rel, f, fo = design(d, within=within, **kw)

    def normal(y):
        G = stats(X, y, g)
        if not within:
            return G
        # Profile four independent pulse intercepts per pointing.
        return G[:, 4:, 4:] - G[:, 4:, :4] @ np.linalg.solve(G[:, :4, :4], G[:, :4, 4:])

    def solve(s):
        ss = s.sum(0)
        return np.vstack([fit(ss)[0], fit(ss - s)[0]])

    def regression(y):
        h = solve(normal(y))
        if within:
            h = np.c_[solve(stats(X[:, :4], y, g)), h]
        return h

    u, w = regression(r), regression(v)
    # The direction is estimated afresh on each deletion.
    phase = np.array([vectors(a) for a in u[:, :4]])
    if orient is not None:
        phase[:] = orient
    phase2 = np.array([vectors(a) for a in w[:, :4]]) if rotate else phase
    su = projection(u[:, 4:], phase)
    sv = projection(w[:, 4:], phase2) / rel[:, None]
    ratio = projection(w[:, :4], phase) / (projection(u[:, :4], phase) * rel[:, None])
    diff = su - sv
    draws = restrict(normal(r - v), phase[0])
    result = np.column_stack([su, sv, diff, sv - su * ratio])
    if not rotate:
        np.testing.assert_allclose(draws[0], diff[0], atol=1e-10)
    return dict(
        coef=result[0],
        deletions=result[1:],
        error=jack(result[1:]),
        flips=draws,
        orient=phase[0],
        carrier=np.array([amp(u[0, :4]), scale * amp(w[0, :4])]),
        carrier_error=np.array([jack(amp(u[1:, :4])), scale * jack(amp(w[1:, :4]))]),
        light=np.array([f.mean(), fo.mean()]),
        ratio=ratio[0],
        scale=scale,
        cross=projection(u[0, 4:] - w[0, 4:], phase[0, :, ::-1] * [-1, 1]),
        leverage=np.bincount(g, z * z) / np.dot(z, z),
        bins=len(np.unique(b)),
        r=np.corrcoef(f, fo)[0, 1],
    )


def pooled(d, **kw):
    a, b = [paired(v, **kw) for v in years(d)]
    out = dict(
        years=[a, b],
        coef=(a["coef"] + b["coef"]) / 2,
        error=np.hypot(a["error"], b["error"]) / 2,
    )
    if not kw.get("rotate", False):
        ss = ((a["flips"][:, None] + b["flips"][None]) / 2).reshape(-1, 2)
        n = np.sum(abs(ss) >= abs(ss[0]) - 1e-10, axis=0)
        p = n / len(ss)
        out.update(
            n=n,
            nflip=len(ss),
            p=p,
            restricted=ss.std(0),
            holm=np.maximum(p, 2 * p.min()).clip(max=1),
        )
    return out


def near(d, grid):
    """At neighboring clocks, test the same paired slope along the real spin direction."""
    t, g, b, X, u, v, z, scale, _, f, fo = design(d)
    h = fit(stats(X, u, g).sum(0))[0][:4]
    carrier = fit(stats(X, u - v, g).sum(0))[0][:4]
    y = u - v - X[:, :4] @ carrier
    phase = vectors(h)
    cols = []
    a = 2 * np.pi * (timing(t) % 1)
    for df in grid:
        angle = (t - t[0]) * DAY * (2 * np.pi * df)
        w = center(
            t,
            b,
            np.column_stack(
                [op(arg + angle) for arg in (a, 2 * a) for op in (np.cos, np.sin)]
            ),
        )
        w = np.c_[w, w * z[:, None]]
        cols.append(projection(np.linalg.solve(w.T @ w, w.T @ y)[4:], phase))
    return np.array(cols)


def phase_trials(d, n, rng, amplitudes):
    """Rotate the paired residuals in phase, together within each HST orbit.

    The random phase applies to the flicker, with the 2:1 relation preserved.
    Inject slopes independently of the fitted interaction. Keep real means and sampling.
    """
    t, g, b, X, u, v, z, scale, _, f, fo = design(d, orbits=True)
    r = np.c_[u, v]
    H = X.T @ X
    co = np.linalg.solve(H, X.T @ r)
    direction = vectors(co[:4, 0])
    # Remove only a stationary spin wave, so the noise still includes actual pulse changes.
    resid = r - X[:, :4] @ co[:4]
    # X in each orbit times a constant harmonic rotation is a phase-shifted design.
    scores = np.array([X[g == i].T @ resid[g == i] for i in np.unique(g)])
    theta = rng.uniform(-np.pi, np.pi, (n, len(scores), 1)) * [1, 2, 1, 2]
    c, s = np.cos(theta), np.sin(theta)
    Z = scores.reshape(len(scores), 4, 2, 2)
    scatter = np.empty((n, 4, 2, 2))
    scatter[:, :, 0] = np.einsum("nij,ijk->njk", c, Z[:, :, 0]) - np.einsum(
        "nij,ijk->njk", s, Z[:, :, 1]
    )
    scatter[:, :, 1] = np.einsum("nij,ijk->njk", s, Z[:, :, 0]) + np.einsum(
        "nij,ijk->njk", c, Z[:, :, 1]
    )
    # Projection onto the actual, unrotated design. This is a score perturbation,
    # not a fresh photometric extraction or a permutation of independent samples.
    noise = np.linalg.solve(H, scatter.reshape(n, 8, 2))
    # A slight lag and finite integration for a 33 s / 16.5 s signal.
    lag = 2 * np.pi * np.array([1, 2]) * 0.6 / 33.0768
    basis = (
        direction * np.cos(lag[:, None])
        + direction[:, ::-1] * [-1, 1] * np.sin(lag[:, None])
    ) * np.sinc(np.arange(1, 3) * 2.48 / 33.0768)[:, None]
    # Flare and pulse spectrum models both include red noise from both channels.
    out = []
    for a, beta in amplitudes:
        trial = noise.copy()
        trial[:, :4] += co[:4]
        trial[:, 4:] += basis.reshape(1, 4, 1) * np.array([a, beta])
        uv = trial[:, :4, 0].reshape(n, 2, 2)
        vec = uv / np.linalg.norm(uv, axis=-1, keepdims=True)
        out.append(projection(trial[:, 4:, 0] - trial[:, 4:, 1], vec))
    return np.array(out)


def controls(d, n=8192):
    rng = np.random.default_rng(470071)
    grid = np.r_[-np.arange(30, 120), np.arange(30, 120)] * 0.0001
    close = np.mean([near(a, grid) for a in years(d)], axis=0)
    inj = [(0, 0), (0.025, 0.025), (0.01, 0), (0.02, 0), (0.03, 0)]
    sims = np.mean([phase_trials(a, n, rng, inj) for a in years(d)], axis=0)
    return close, sims


def highlow(d):
    t, g, b, X, u, v, z, scale, _, f, fo = design(d)
    q = fit(stats(X, u, g).sum(0))[0]
    phase = vectors(q[:4])
    out = []
    for a in (f <= np.median(f), f >= np.quantile(f, 0.9)):
        nu = fit(stats(X[a, :4], u[a], g[a]).sum(0))[0]
        nv = fit(stats(X[a, :4], v[a] * scale, g[a]).sum(0))[0]
        out.append(
            np.r_[
                f[a].mean(), fo[a].mean(), projection(nu, phase), projection(nv, phase)
            ]
        )
    return np.array(out)


def common_gain(d, within=False, **kw):
    """Fractional response difference between the two UV harmonics.

    If throughput only multiplies a stable pulse, both amplitudes have
    the same local fractional derivative even for large changes of mean.
    Quadrature terms stay free. Linearize about the constrained optimum.
    """
    t, g, b, X, u, v, z, sc, _, f, fo = design(d, within=within, **kw)
    # Within pointings, form independent slope information while keeping
    # a single reference waveform for the fractional-change units.
    if within:
        s = stats(X, u, g)
        slope = s[:, 4:, 4:] - s[:, 4:, :4] @ np.linalg.solve(
            s[:, :4, :4], s[:, :4, 4:]
        )
        h = np.zeros_like(s)
        h[:, :4, :4] = s[:, :4, :4]
        h[:, :4, 8] = s[:, :4, 8]
        h[:, 4:, 4:] = slope
    else:
        h = stats(X, u, g)
    ss = h.sum(0)
    a = fit(ss)[0]
    ad = fit(ss - h)[0]

    def frac(a):
        p = a[..., :4].reshape(*a.shape[:-1], 2, 2)
        q = a[..., 4:].reshape(p.shape)
        return f.mean() * (p * q).sum(-1) / (p * p).sum(-1)

    def gradient(a):
        p, q = a.reshape(2, 2, 2)
        norm = (p * p).sum(1, keepdims=True)
        m = f.mean() * np.array([[1], [-1]]) / norm
        return np.r_[
            (m * (q - 2 * p * (p * q).sum(1, keepdims=True) / norm)).ravel(),
            (m * p).ravel(),
        ]

    def diff(a):
        return frac(a) @ np.array([1.0, -1.0])

    arr = a.copy()
    for _ in range(50):
        j = gradient(arr)
        direction = np.linalg.solve(ss[:8, :8], j)
        nxt = a - direction * ((a - arr) @ j + diff(arr)) / (j @ direction)
        if np.max(abs(nxt - arr)) < 1e-11:
            break
        arr = nxt
    assert abs(diff(arr)) < 1e-8
    score = (h[:, :8, 8] - h[:, :8, :8] @ arr) @ direction
    flips = 1 - 2 * ((np.arange(2 ** len(h))[:, None] >> np.arange(len(h))) & 1)
    return frac(a), diff(a), jack(diff(ad)), flips @ score


def grey(d, **kw):
    a, b = [common_gain(y, **kw) for y in years(d)]
    sim = (a[-1][:, None] + b[-1][None]) / 2
    return (
        np.array([a[0], b[0]]),
        (a[1] + b[1]) / 2,
        np.hypot(a[2], b[2]) / 2,
        (abs(sim) >= abs(sim[0, 0]) - 1e-10).mean(),
    )


def delay_fit(d, c=2):
    """Scan the time-delay amplitude independently of the pulse amplitudes."""
    t, g, b, x, r, f = blockprep(d, c=c)
    g = np.cumsum(np.r_[False, np.diff(t) * DAY > 2000]).astype(int)
    grid = np.arange(-3.0, 4.011, 0.04)
    traces = []
    for delay in grid:
        x = center(t, b, harmonics(timing(t, delay)))
        s = stats(x, r, g)
        traces.append(np.r_[fit(s.sum(0))[1], fit(s.sum(0) - s)[1]])
    a = np.array(traces)
    i = a.argmax(0)
    assert i.min() > 0 and i.max() < len(grid) - 1
    v = np.arange(len(i))
    l, h, j = a[i - 1, v], a[i, v], a[i + 1, v]
    peak = grid[i] + 0.02 * (l - j) / (l + j - 2 * h)
    return peak[0], jack(peak[1:]), peak[1:].min(), peak[1:].max()


def orbital_stress(d, modes=1):
    """Retrospective rival: orbital pulse changes unrelated to flaring."""
    from pulse import orbit

    t, g, b, X, r, v, z, scale, rel, f, fo = design(d)
    m = np.bincount(b, t) / np.bincount(b)
    axis = vectors(fit(stats(X, r, g).sum(0))[0][:4])
    # Both instantaneous spin quadratures can vary with orbital phase.
    terms = [X[:, :4]]
    for j in range(1, modes + 1):
        angle = 2 * np.pi * j * orbit(m[b])
        for op in (np.cos, np.sin):
            terms.append(op(angle)[:, None] * X[:, :4])
    W = np.column_stack(terms + [X[:, 4:]])
    s = stats(W, r - v, g)
    a = fit(s.sum(0))[0]
    de = fit(s.sum(0) - s)[0]
    return projection(a[-4:], axis), jack(projection(de[:, -4:], axis))


def inject(d, draws=256):
    """Re-fit nuisance terms, directions and brightness levels in raw-series trials.

    Rephase the actual flicker by shifting whole HST orbits relative to a new
    clock. Preserve color, gaps within orbits, and unresolved pulse variations.
    """
    from pulse import P

    rng = np.random.default_rng(330924)
    trials = []
    for y in years(d):
        t, g, b, X, u, v, z, k, _, f, fo = design(y, orbits=True)
        h = harmonics(timing(t))
        # Subtract a steady wave only. Put it back over the rephased flux below.
        wave = np.linalg.lstsq(X[:, :4], np.c_[u, v * k], rcond=None)[0]
        residual = y.copy()
        residual[:, [2, -1]] -= h @ wave
        # Define the injected incremental amplitude **in each band's own light**.
        levels = np.c_[f - f.mean(), fo - fo.mean()]
        trials.append((residual, wave, levels, g))
    scenarios = [(0.0, 0.0), (0.02, 0.02), (0.02, 0.0)]
    prob = np.zeros((draws, len(scenarios), 2))
    values = np.zeros_like(prob)
    for i in range(draws):
        both = []
        for series, wave, levels, g in trials:
            shifted = series.copy()
            shifted[:, 0] += rng.uniform(-0.5, 0.5, g.max() + 1)[g] * P
            assert (np.diff(shifted[:, 0]) > 0).all()
            # Slight delay mismatch and a varying phase offset. Independent
            # non-sinusoidal pulse includes a small third harmonic.
            phi = timing(shifted[:, 0], 2.00) + rng.normal(0, 0.01, g.max() + 1)[g]
            base = harmonics(phi) @ wave
            shifted[:, [2, -1]] += base + 0.05 * np.cos(6 * np.pi * (phi % 1))[
                :, None
            ] * amp(wave[:, 0])[1] * np.array(
                [1.0, amp(wave[:, 1])[1] / amp(wave[:, 0])[1]]
            )
            # Exposure-smeared modulation exactly common to the two colors under the null.
            transfer = np.sinc(np.arange(1, 3) * 2.48 / (P * DAY))
            mod = (
                harmonics(phi + 0.6 / (P * DAY))
                @ (vectors(wave[:, 0]) * transfer[:, None]).ravel()
            )
            both.append((shifted, mod[:, None] * levels))
        for j, slope in enumerate(scenarios):
            test = np.vstack([a for a, _ in both])
            test[:, [2, -1]] += np.vstack([b for _, b in both]) * slope
            res = pooled(test)
            same = np.all([s["coef"][4:6] > 0 for s in res["years"]], axis=0)
            prob[i, j] = (res["holm"] < 0.05) & same
            values[i, j] = res["coef"][4:6]
    return prob.sum(0), np.any(prob, axis=2).sum(0), values.mean(0), values.std(0)
