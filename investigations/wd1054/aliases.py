"""Profile a single frequency with changing positive amplitudes and aliases."""

import numpy as np
from scipy.optimize import minimize
from scipy.signal import find_peaks

from clock import LONG, TAU, F, wrap

KEYS = [9, 36, 63, 90, 100]
RIVALS = [
    (F, 0.33493425260738),
    (62.34835813, -0.29351684),
    (62.34698404, 0.30051328),
    (62.3469906, 0.3044793),
]


def stack(rows, df):
    return np.array(
        [
            ((r["c"][:, 0] + 1j * r["c"][:, 1]) * r["w"])
            @ np.exp(1j * TAU * np.outer(r["t"], df))
            for r in rows
        ]
    )


def refined(rows, shrink=1):
    err = np.array([r["err"] for r in rows]) * shrink
    grid = np.linspace(-0.05, 0.05, 4097)
    z = stack(rows, grid) / err[:, None]
    free = (abs(z) ** 2).sum(axis=0)
    angle = np.arange(128) / 128
    # Evaluate arbitrary common phase and profile out a nonnegative amplitude
    # per sector. Search the full band, refine its best 32 peaks incl. eligible endpoints.
    imp = sum(
        np.maximum(0, (x[:, None] * np.exp(-1j * TAU * angle)).real) ** 2 for x in z
    )
    scores = imp.max(1)
    ii = find_peaks(np.r_[-1, scores, -1])[0] - 1

    def obj(p):
        x = (stack(rows, [p[0] / 1e4])[:, 0] * np.exp(-1j * TAU * p[1])).real / err
        return -np.sum(np.maximum(x, 0) ** 2)

    modes = []
    for i in ii[np.argsort(-scores[ii])][:32]:
        v = minimize(
            obj,
            [grid[i] * 1e4, angle[imp[i].argmax()]],
            method="Nelder-Mead",
            bounds=[(-500, 500), (None, None)],
            options={
                "xatol": 1e-8,
                "initial_simplex": np.array([grid[i] * 1e4, angle[imp[i].argmax()]])
                + np.array([[0.0, 0.0], [0.06, 0.0], [0.0, 0.01]]),
            },
        )
        assert v.success
        f = v.x[0] / 1e4
        ph = wrap(v.x[1])
        coeff = stack(rows, [f])[:, 0] * np.exp(-1j * TAU * ph)
        modes.append(
            [f + F, ph, -v.fun, free.max() + v.fun, *np.maximum(0, coeff.real) * 1e3]
        )
    return np.array(sorted(modes, key=lambda x: -x[2])), (grid, free, scores)


def residual_null(rows, fit, n=4096, inflate=1.0):
    """Stress an intact clock. Deliberately grant it no frequency or phase refit.

    For the competing model use a common frequency over the full band and
    one free phase per sector. A refit of the intact clock can only improve
    its score, so we over-count the apparent failures in these simulations.
    """
    f, theta = fit[:2]
    rng = np.random.default_rng(226)
    grids = np.linspace(-0.05, 0.05, 1025)
    stats = np.zeros((n, len(grids)))
    rigid = np.zeros(n)
    for r in rows:
        x = r["c"][:, 0] + 1j * r["c"][:, 1]
        t = r["t"]
        w = r["w"]
        carrier = np.exp(1j * TAU * (theta - (f - F) * t))
        residual = x * np.conj(carrier)
        residual -= w @ residual
        b = np.unique(np.floor(t / (2 * LONG)), return_inverse=True)[1]
        # Circular rotations within two-orbit clusters. Ensure per-component
        # scatter in the mean matches the conservative adopted error.
        scale = np.linalg.norm(
            [w[b == i] @ residual[b == i] for i in np.unique(b)]
        ) / np.sqrt(2)
        noise = (
            np.exp(1j * TAU * rng.random((n, b.max() + 1)))[:, b]
            * residual
            * (inflate * r["err"] / scale)
        )
        mock = (noise + r["amp"]) * w / r["err"]
        rigid += np.maximum(0, mock.sum(axis=1).real) ** 2
        stats += abs((mock * carrier) @ np.exp(1j * TAU * np.outer(t, grids))) ** 2
    loss = stats.max(axis=1) - rigid
    return np.sum(loss >= fit[3]), np.quantile(loss, [0.95, 0.99, 0.999])


def campaigns(curve):
    """Blocks for the joint scan. Ground code fits each visit exactly at f0,
    then rotates it about its own precision-weighted mean time at other f.
    """
    from clock import unit
    from ground import fit

    result = []
    for j in range(4):
        v = curve[curve[:, 5] == j]
        primary = fit(v)
        dates = []
        terms = []
        weights = []
        for visit in np.unique(v[:, 4]):
            t, y, s, dt = v[v[:, 4] == visit, :4].T
            x = t - t.mean()
            X = (
                np.column_stack(
                    [
                        unit(F * t) * np.sinc(dt[:, None] * F / 86400),
                        np.ones(len(t)),
                        x,
                        x**2,
                    ]
                )
                / s[:, None]
            )
            c = np.linalg.lstsq(X, y / s, rcond=None)[0][:2]
            ivar = s**-2
            dates.append(np.average(t, weights=ivar))
            terms.append(c)
            weights.append(ivar.sum())
        wt = np.array(weights) / sum(weights)
        c = np.array(terms)
        # Retain at least the campaign error from the exact fit. Use
        # reweighted scatter of visits too, with the same visiting groups.
        t = np.array(dates)
        diff = (c - wt @ c) * wt[:, None]
        err = primary["err"]
        for g in [np.arange(len(t)), np.floor(t)]:
            k, idx = np.unique(g, return_inverse=True)
            parts = np.zeros((len(k), 2))
            np.add.at(parts, idx, diff)
            err = max(
                err, np.linalg.norm(parts, ord=2) * np.sqrt(len(k) / (len(k) - 1))
            )
        result.append(
            {
                "k": -j - 1,
                "t": t,
                "c": c,
                "w": wt,
                "err": err,
                "amp": np.linalg.norm(wt @ c),
            }
        )
    return result


def constant_lag(space, ground):
    """One frequency and two independent phases. Refine all three jointly."""
    grid = np.linspace(-.05, .05, 4097)
    angle = np.arange(128) / 128
    rows = space + ground
    err = np.array([r["err"] for r in rows])
    group = np.arange(len(rows)) >= len(space)
    z = stack(rows, grid) / err[:, None]
    power = np.array([sum(np.maximum(0, (x[:, None] * np.exp(-1j*TAU*angle)).real)**2
                          for x in z[group == k]) for k in (0, 1)])
    scores = power.max(2).sum(0)
    peaks = find_peaks(np.r_[-1, scores, -1])[0] - 1

    def loss(x):
        phase = np.where(group, x[2], x[1])
        v = stack(rows, [x[0]/1e4])[:, 0] * np.exp(-1j*TAU*phase) / err
        return -np.sum(np.maximum(0, v.real)**2)

    trials = []
    for i in peaks[np.argsort(-scores[peaks])][:32]:
        start = np.r_[grid[i]*1e4, angle[power[:, i].argmax(1)]]
        trial = minimize(loss, start, method="Nelder-Mead",
                         bounds=[(-500, 500), (None, None), (None, None)],
                         options={"xatol": 1e-8,
                                  "initial_simplex": start + np.r_[np.zeros((1, 3)),
                                                                    np.diag([.06, .01, .01])]})
        assert trial.success
        trials.append([-trial.fun, F + trial.x[0]/1e4, *wrap(trial.x[1:])])
    return max(trials)


def joint(rows, curve):
    from ground import fit

    obs = campaigns(curve)
    allrows = rows + obs
    modes, (_, free, _gain) = refined(allrows)
    # Extra freedom for a constant passband delay. No absolute time tie.
    separate = constant_lag(rows, obs)
    print("Joint, free phases, split passbands", modes[:3], free.max(), separate)
    best = modes[0]
    for r in obs:
        k = -1 - r["k"]
        z = fit(curve[curve[:, 5] == k], best[0])["z"]
        approx = stack([r], [best[0] - F])[0, 0]
        print(
            "rotation error (ppt)",
            1000 * abs(approx - complex(*z)),
            "error",
            r["err"] * 1000,
        )
    return modes, free.max() - separate[0]


def beating(rows):
    """Retrospective rival. Two sinusoids with fixed, generally unequal
    amplitudes in fractional light. Search the full pair of frequencies.
    """
    from clock import GROUND

    t = np.concatenate([r["t"] for r in rows])
    c = np.concatenate([r["c"][:, 0] + 1j * r["c"][:, 1] for r in rows])
    w = np.concatenate([r["w"] / r["err"] ** 2 for r in rows])
    grid = np.linspace(-0.05, 0.05, 2049)
    e = np.exp(1j * TAU * np.outer(grid, t))
    z = e @ (w * c)
    # Double the grid of separations to cover the largest frequency difference.
    corr = (
        np.exp(1j * TAU * np.outer(np.arange(len(grid)) * (grid[1] - grid[0]), t)) @ w
    )
    val = abs(z) ** 2
    high = -np.inf
    for i in range(1, len(grid)):
        cross = corr[1 : i + 1][::-1]
        den = w.sum() ** 2 - abs(cross) ** 2
        scores = (
            w.sum() * (val[i] + val[:i]) - 2 * np.real(z[i].conjugate() * cross * z[:i])
        ) / den
        j = scores.argmax()
        if scores[j] > high:
            best = [grid[j], grid[i]]
            high = scores[j]

    def solve(freq):
        des = np.exp(-1j * TAU * np.outer(t, freq))
        coeff = np.linalg.lstsq(des * np.sqrt(w[:, None]), c * np.sqrt(w), rcond=None)[
            0
        ]
        return np.sum(w * abs(des @ coeff) ** 2), coeff

    def obj(q):
        return -solve(q / 1e4)[0]

    result = minimize(
        obj,
        np.array(best) * 1e4,
        method="Nelder-Mead",
        bounds=[(-500, 500)] * 2,
        options={
            "initial_simplex": np.array(best) * 1e4
            + np.array([[0.0, 0.0], [0.08, 0.0], [0.0, 0.08]]),
            "xatol": 1e-8,
        },
    )
    assert result.success
    freq = result.x / 1e4
    score, coeff = solve(freq)
    return freq + F, score, coeff, solve(np.array([0, GROUND - F]))[0]


def curved(rows, steps=16):
    """Retrospective linear drift in frequency. Time in 1300-day units about BJD 2459800."""
    x = np.concatenate([(r["t"] - 800) / 1300 for r in rows])
    z = np.concatenate([(r["c"][:, 0] + 1j * r["c"][:, 1]) * r["w"] / r["err"] for r in rows])
    edges = np.cumsum([0] + [len(r["t"]) for r in rows])[:-1]
    freq = np.linspace(-65, 65, 130 * steps + 1)
    carrier = np.exp(1j * TAU * np.outer(freq, x)) * z
    angles = np.exp(-1j * TAU * np.arange(32) / 32)
    peaks = []
    for v in np.linspace(-8, 8, 16 * steps + 1):
        q = np.add.reduceat(carrier * np.exp(1j * TAU * v * x**2), edges, axis=1)
        # Dropping positivity gives an analytic upper bound at every frequency.
        upper = ((abs(q)**2).sum(1) + abs((q*q).sum(1))) / 2
        ix = np.flatnonzero(upper >= (peaks[-1][0] if len(peaks) == 64 else 0))
        if not len(ix):
            continue
        grid = np.maximum(0, (q[ix, :, None] * angles).real)**2
        score = grid.sum(axis=1)
        for j in np.argsort(score.max(1))[-64:]:
            peaks.append([score[j].max(), freq[ix[j]], v, score[j].argmax() / 32])
        peaks = sorted(peaks, reverse=True)[:64]

    def loss(p):
        u, v, theta = p
        proj = z * np.exp(1j * TAU * (x * (u + v*x) - theta))
        return -np.sum(np.maximum(np.add.reduceat(proj.real, edges), 0)**2)

    modes = []
    for _, *p in peaks:
        fit = minimize(
            loss, p, method="Nelder-Mead",
            bounds=[(-65, 65), (-8, 8), (None, None)],
            options={"initial_simplex": np.array(p) + np.vstack([np.zeros(3), np.eye(3)*.01])},
        )
        assert fit.success
        modes.append([-fit.fun, *fit.x])
    return np.array(sorted(modes, reverse=True))


def drift_test(rows):
    """Fit all data and backtest by excluding the last TESS season."""
    modes = curved(rows)
    opposite = modes[modes[:, 2] * modes[0, 2] < 0][0]
    early = curved([r for r in rows if r["k"] != 100])[0]
    final = next(r for r in rows if r["k"] == 100)
    x = (final["t"] - 800) / 1300
    _, u, v, theta = early
    c = final["c"][:, 0] + 1j * final["c"][:, 1]
    residual = final["w"] @ (c * np.exp(1j * TAU * (x * (u + v*x) - theta)))
    return modes[0], opposite, early, np.angle(residual) / TAU
