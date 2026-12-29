"""Fixed-period challenge, recovery in real cadences and full-search nulls."""

import numpy as np

from search import (
    Search,
    alpha,
    design,
    groups,
    orient,
    outer,
    partial,
    plate,
    size,
    weights,
)

P = 0.60 * 365.25
FLOOR = 0.1


def random_tracks(a, period, mass, e, n, rng):
    """Random inclinations isotropic and mean anomalies uniform in time."""
    ci = rng.uniform(-1.0, 1.0, n)
    node, w = rng.uniform(-np.pi, np.pi, (2, n))
    ph = rng.random(n)
    beta = orient(node, ci, w) * alpha(period, mass)
    return np.einsum("sni,si->ns", design(a, period, e, ph), beta)


def fixed(a, y, period=P, floor=FLOOR, nuisance=None, draws=2048, projection=None):
    x = plate(a)
    if nuisance is not None:
        x = np.c_[x, nuisance]
    e = weights(a, floor)
    z = design(a, period)
    if projection is not None:
        z = z @ projection
    dim = z.shape[-1]

    def norm(b):
        return size(b) if dim == 4 else np.linalg.norm(b, axis=-1)

    m = np.c_[x, z] / e[:, None]
    inverse = np.linalg.pinv(m)
    v = y / e
    b = inverse @ v
    res = v - m @ b
    null = partial(v, np.linalg.qr(x / e[:, None])[0])
    # Whole-block wild residuals. Inflate for leverage of these same groups.
    radii = []
    rng = np.random.default_rng(510123)
    for dt in [1.0, 35.0]:
        g = np.cumsum(np.r_[False, np.diff(a[:, 0]) > dt])
        contributions = []
        for i in np.unique(g):
            sel = g == i
            block = np.eye(sel.sum()) - m[sel] @ inverse[:, sel]
            ev, r = np.linalg.eigh(block)
            w = r @ ((r.T @ res[sel]) / np.sqrt(np.maximum(ev, 1.0e-8)))
            contributions.append(inverse[-dim:, sel] @ w)
        eps = rng.choice([-1.0, 1.0], (draws, len(contributions))) @ np.array(
            contributions
        )
        radii.append(np.quantile(norm(eps), 0.99))
    # Don't report better precision than implied by visit errors under independence.
    gaussian = rng.standard_normal((draws, len(a))) @ inverse[-dim:].T
    radii.append(np.quantile(norm(gaussian), 0.99))
    return {
        "amp": float(norm(b[-dim:])),
        "coef": b[-dim:],
        "radii": np.array(radii),
        "cap": float(norm(b[-dim:]) + max(radii)),
        "gain": null @ null - res @ res,
        "cost": res @ res,
        "rank": np.linalg.matrix_rank(m),
    }


def benchmark():
    d = np.load("stars.npz", allow_pickle=False)
    for i in range(2):
        a = d["a" + str(i)]
        search = Search(a, FLOOR)
        sol = search.refine(a[:, 7])
        print(
            "benchmark",
            i,
            "n=",
            len(a),
            [
                (
                    v["orbit"].round(3).tolist(),
                    round(float(v["amp"]), 3),
                    round(float(v["gain"]), 1),
                )
                for v in sol[:2]
            ],
        )
        assert abs(sol[0]["orbit"][0] / [2089.0, 571.3][i] - 1) < 0.15


def simulation(s, y, injected, period=P):
    gains, chi = s.scores(np.c_[y, y[:, None] + injected])
    best = gains.argmax(0)
    peak = gains[best, np.arange(len(best))]
    # Treat the best eccentric candidate as seven parameters beyond the plate.
    z = peak / np.maximum(1.0, (chi - peak) / (len(s.a) - s.q.shape[1] - 7))
    right = abs(s.grid[best, 0] / period - 1) < 0.15
    return z, right, s.grid[best, 0]


def comparison(verbose=False):
    d = np.load("stars.npz", allow_pickle=False)
    out = []
    for i in range(2, 50):
        a = d["a" + str(i)]
        if len(a) < 30 or np.ptp(a[:, 0]) < 1200:
            print("insufficient baseline", d["roster"][i], len(a))
            continue
        e = weights(a, FLOOR)
        y = a[:, 7]
        s = Search(a, FLOOR)
        r = partial(y / e, s.q) * e
        scatter = np.median(np.abs(r)) * 1.4826
        challenge = fixed(a, y)
        rng = np.random.default_rng(20261228 + i)
        inj = random_tracks(a, P, 20, 0.10, 32, rng)
        z, right, periods = simulation(s, y, inj)
        x = np.c_[plate(a), design(a, P)] / e[:, None]
        values = size((np.linalg.pinv(x)[-4:] @ ((y[:, None] + inj) / e[:, None])).T)
        rec = np.sum(right[1:] & (z[1:] >= 40))
        if verbose:
            print(
                i - 2,
                len(a),
                np.round(
                    [
                        scatter,
                        z[0],
                        periods[0],
                        challenge["amp"],
                        challenge["cap"],
                        rec,
                    ],
                    3,
                ),
            )
        out.append(
            [
                i - 2,
                len(a),
                np.median(a[:, 8]),
                scatter,
                z[0],
                periods[0],
                challenge["amp"],
                challenge["cap"],
                rec,
                np.sum(values + max(challenge["radii"]) < alpha(P, 20)),
            ]
        )
    out = np.array(out)
    for sel in [out, out[out[:, 3] < 0.33]]:
        print(
            "controls, typical, raw triggers, recovered, trials, missed coverage",
            len(sel),
            np.median(sel, 0).round(3),
            sum(sel[:, 4] >= 40),
            sel[:, 8].sum(),
            32 * len(sel),
            sel[:, 9].sum(),
        )
    return out


def simulate_geometry():
    # Position-blind sensitivity, 0.14 mas visit errors plus 0.1 mas group jitter.
    a = np.load("design.npz")["a"]
    a = np.c_[a, np.zeros(len(a)), np.full(len(a), 0.14)]
    g = groups(a)
    s = Search(a, FLOOR)
    rng = np.random.default_rng(5161)
    n = 256
    y = (
        rng.normal(0, 0.14, (len(a), n))
        + rng.normal(0, 0.1, (g.max() + 1, n))[g]
        + outer(a)[0][:, None]
    )
    out = []
    for m, e in [(0, 0), (10, 0.10), (20, 0.1), (20, 0.35), (20, 0.65), (40, 0.10)]:
        z, right, _periods = simulation(
            s, np.zeros(len(a)), y + random_tracks(a, P, m, e, n, rng)
        )
        print(
            "geometry",
            m,
            e,
            "recover",
            sum((z[1:] >= 40) & right[1:]),
            "above",
            sum(z[1:] >= 40),
            "p50 and p99",
            np.percentile(z[1:], [50, 99]).round(2),
        )
        out.append([sum((z[1:] >= 40) & right[1:]), sum(z[1:] >= 40)])
    return np.array(out)


def linked(plane=1):
    # Two orthogonal vectors spanning projected circular orbits in b's plane.
    # Degenerate node flip simply reverses the phase of a circular orbit.
    return orient(
        np.deg2rad(37.1), plane * np.cos(np.deg2rad(152.6)), np.array([0.0, np.pi / 2])
    ).T


def scenarios(a):
    g = a[a[:, 10] >= 3].copy()
    g[:, 7:9] = g[:, 11:13]
    angle = np.arctan2(a[:, 5], a[:, 4])
    harm = np.column_stack([f(n * angle) for f in (np.cos, np.sin) for n in (2, 3)])
    trials = [
        ("all", a, 4.0, 0.1, None),
        ("AGIS", g, 4.0, 0.1, None),
        ("nine", a[a[:, 9] == 9], 4.0, 0.1, None),
        ("internal <0.2", a[a[:, 8] < 0.2], 4.0, 0.1, None),
        ("scan terms", a, 4.0, 0.1, harm),
        ("small floor", a, 4.0, 0.05, None),
        ("large floor", a, 4.0, 0.20, None),
        ("no b", a, 0, 0.1, None),
        ("heavy b", a, 12, 0.1, None),
        ("distinct", a[np.diff(a[:, 0], prepend=0) > 0.001], 4.0, 0.1, None),
    ]
    for name, u, m, f, h in trials:
        yield name, u, u[:, 7] - outer(u, m)[0], f, h


def mass(period, amplitude):
    # Invert Kepler's law, allowing for companion mass.
    lo, hi = (
        np.zeros_like(np.asarray(amplitude)),
        np.full_like(np.asarray(amplitude), 1.0e5, dtype=float),
    )
    for _ in range(50):
        m = (lo + hi) / 2
        k = alpha(period, m) < amplitude
        lo, hi = np.where(k, m, lo), np.where(k, hi, m)
    return (lo + hi) / 2


MODE = 365.25 * np.sqrt(np.array([0.8, 2.1]) ** 3 / (1.55 + 20 / 1047.35))


def curve(a):
    periods = np.unique(
        np.r_[
            1 / np.arange(1 / 1600, 1 / 48, 1 / (1950 * 7)),
            np.arange(420, 1601, 10),
            48,
            69,
            100,
            150,
            200,
            P,
            231.5,
            257.5,
            300,
            340,
            365.25,
            380,
            400,
            678,
            MODE,
            1600,
        ]
    )
    out = []
    for name, u, y, f, h in scenarios(a):
        # Full curves for nominal and quality/scan cuts. The entire suite is
        # evaluated at the three physical examples.
        values = periods if name in ("all", "AGIS", "scan terms") else [P, *MODE]
        for p in values:
            out.append(
                [
                    p,
                    name,
                    len(u),
                    *(
                        fixed(u, y, p, f, h, projection=pr)["cap"]
                        for pr in [None, linked(), linked(-1)]
                    ),
                ]
            )
    return out


def empirical(a, n=256):
    rng = np.random.default_rng(3151)
    s = Search(a)
    resid = partial((a[:, 7] - outer(a)[0]) / s.err, s.q) * s.err
    g = groups(a)
    noise = rng.choice([-1.0, 1.0], (g.max() + 1, n))[g] * resid[:, None]
    rows = []
    for p in [100.0, MODE[0], P, 231.5, 365.25, 450.0, MODE[1], 1200.0, 1600.0]:
        for m, e, plane in [
            (20.0, 0.10, False),
            (20.0, 0.35, False),
            (20.0, 0.65, False),
            (20.0, 0.10, True),
            (10.0, 0.10, True),
        ]:
            if plane:
                ph = rng.random(n)
                w = rng.uniform(-np.pi, np.pi, n)
                coeff = alpha(p, m) * orient(
                    np.deg2rad(37.1), np.cos(np.deg2rad(152.6)), w
                )
                sig = np.einsum("sni,si->ns", design(a, p, e, ph), coeff)
            else:
                sig = random_tracks(a, p, m, e, n, rng)
            z, right, _ = simulation(s, np.zeros(len(a)), noise + sig, p)
            rows.append(
                [
                    p,
                    m,
                    e,
                    int(plane),
                    np.sum(z[1:] >= 40),
                    np.sum((z[1:] >= 40) & right[1:]),
                ]
            )
    return np.array(rows)


def attenuation(a, period, e, plane=1, floor=0.1, extra=None, nphase=256):
    """Smallest circular response over orientation in a specified plane.

    At fixed pericenter time the two basis vectors multiply cos and sin
    of the argument of pericenter. Sample that time. Return the worst
    response over the continuum of arguments via a 2x2 SVD.
    """
    z = linked(plane)
    x = plate(a)
    if extra is not None:
        x = np.c_[x, extra]
    w = 1 / weights(a, floor)
    h = np.linalg.pinv(np.c_[x, design(a, period) @ z] * w[:, None])[-2:] * w
    u = h @ (design(a, period, e, np.arange(nphase) / nphase) @ z)
    return np.min(np.linalg.svd(u, compute_uv=False))


def coplanar(a, e, period):
    values = []
    for name, u, y, f, h in scenarios(a):
        for sign in [1, -1]:
            ceiling = fixed(u, y, period, f, h, projection=linked(sign))["cap"]
            amin = attenuation(u, period, e, sign, f, h)
            values.append([sign, ceiling, amin, ceiling / amin])
    vals = np.array(values)
    return float(mass(period, vals[:, 3].max())), vals[:, 2].min()


def peaks(a, top=6):
    # Retrospective circular comparison only. Independent frequencies
    # need not give independent projected motions on a scanning satellite.
    from scipy.optimize import minimize_scalar

    from search import scan_grid

    grid = scan_grid(a, ell=False)
    s = Search(a, grid=grid)
    y = a[:, 7] - outer(a)[0]
    g = s.scores(y)[0][:, 0]
    peaks = np.flatnonzero((g[1:-1] > g[2:]) & (g[1:-1] > g[:-2])) + 1
    values = []
    for i in peaks[np.argsort(-g[peaks])[:top]]:
        p = minimize_scalar(
            lambda p: -s.fit(y, (p, 0.0, 0.0))["gain"],
            bounds=(grid[i + 1, 0], grid[i - 1, 0]),
            method="bounded",
        ).x
        v = s.fit(y, (p, 0.0, 0.0))
        values.append(np.r_[v["gain"], v["amp"], p, 0.0, 0.0, v["coef"]])
    return np.array(values)


def summarize(rows):
    """Pointwise ceilings in mas, with nominal and across-variant maxima."""
    p = np.unique([v[0] for v in rows])
    values = []
    for period in p:
        use = [v for v in rows if v[0] == period]
        assert use[0][1] == "all"
        x = np.array([r[3:] for r in use])
        values.append([period, len(use), *x[0], *np.max(x, 0)])
    return np.array(values)


def tilt(a):
    result = []
    for name, u, y, f, h in scenarios(a):
        row = fixed(u, y, P, f, h)
        minor = np.linalg.svd(row["coef"].reshape(2, 2), compute_uv=False)[1]
        # Both singular values move by at most the perturbation norm.
        q = (minor + max(row["radii"])) / alpha(P, 20)
        result.append([minor, row["cap"], np.degrees(np.arccos(min(q, 1)))])
    return np.array(result)
