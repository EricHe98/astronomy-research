"""One out-of-sample forecast, with profile and spacecraft checks."""

import numpy as np

from calibrate import FLOOR, curvature, shifts
from clockfit import BROAD, MIN, P1, P2, SHARP, M, P, align, correction, fit, jack

IDS = ("H6", "H98", "H110")
BANDS = (SHARP, BROAD, (5, 10), (11, 25))
VARIANTS = {
    "primary": {},
    "larger": {"col": 2},
    "pipeline corrected": {"col": 3},
    "3 days": {"days": 3},
    "8 days": {"days": 8},
    "cubic baseline": {"deg": 3},
    "4 MAD scales": {"limit": 4},
    "curved within": {"curve": True},
    "25 waves": {"n": 25},
    "40 waves": {"n": 40},
}


def series(data, **opt):
    return [fit(data[key], **opt) for key in IDS]


def weights(t):
    s = (t[2] - t[0]) / (t[1] - t[0])
    return np.array([s - 1, -s, 1.0])


def historic(t, quartic=False):
    # Mikulášek arXiv:1702.07569, Eqs. 22,24 and Table 1.
    p = 1.5387286
    x = (t + 3651.29) / p
    a = x**2 + 4486 * x - 9.111e6
    b = x**3 + 5371 * x**2 - 1.005e7 * x - 8.060e9
    c = x**4 + 6283 * x**3 - 1.035e7 * x**2 - 4.055e10 * x + 4.001e13
    return (
        x
        - 1.12e-8 * a / 2
        + 3.05e-12 * p * b / 6
        - (1.0e-16 * p * p * c / 24 if quartic else 0)
    )


def variation(z):
    return np.stack([np.zeros(4), shifts(z[0], z[1]), shifts(z[0], z[2])])


def local(z, lag, n):
    # In each region allow a change of level and scale plus a small lag
    # (first derivative). Regions are correlated by the Fourier projection.
    k = np.arange(5, 26)
    phi = np.arange(2400) / 2400
    basis = np.exp(2j * np.pi * np.outer(phi, k))
    shapes = [
        (basis @ (v[k - 1] * np.exp(-2j * np.pi * k * l / MIN))).real
        for v, l in zip(z, lag, strict=True)
    ]
    dy = (basis @ (z[0][k - 1] * 2j * np.pi * k / MIN)).real
    x = np.column_stack([shapes[0], dy, np.ones(len(phi))])
    offsets = []
    for cut in np.array_split(np.arange(len(phi)), n):
        a, b, _ = np.linalg.lstsq(x[cut], np.stack(shapes, axis=1)[cut], rcond=None)[0]
        assert min(a) > 0.5
        offsets.append(b / a)
    return np.stack(offsets)


def effective(t, minutes):
    # First-order constant derivative giving this curvature. Seconds/year.
    return -minutes * 2 * P * 31557600 / 1440 / ((t[2] - t[0]) * (t[2] - t[1]))


def interval_period(ts, shift):
    delta = ts[-1] - ts[0]
    return delta / (delta / P + shift / MIN)


def evaluate(data):
    f = series(data)
    t = np.array([v.time.mean() for v in f])
    w = weights(t)
    z = [v.z for v in f]
    lag = variation(z)
    test = w @ lag
    v = [test]
    for key, opts in list(VARIANTS.items())[1:]:
        check = series(data, **opts)
        v.append(
            weights([b.time.mean() for b in check]) @ variation([b.z for b in check])
        )
    block = np.array(
        [[jack(a, z[0], band)[:, 1].max() for band in BANDS[:2]] for a in f]
    )
    error = np.maximum(block, FLOOR)
    primary = np.sqrt(w**2 @ error**2)
    err = np.maximum(primary, np.max(abs(np.array(v) - test), axis=0)[:2])
    # Worst RMS over both populations of deliberately changing features.
    err[0] = max(err[0], 0.833)
    regions = {n: test[0] + local(z, lag[:, 0], n) @ w for n in (6, 8, 12)}
    # Stress test, not SE of the mean. Do not divide by sqrt(n).
    stress = max([err[0], *[np.std(v, ddof=1) for v in regions.values()]])
    return f, t, w, lag, test, block, err, stress, regions, np.array(v)


def audit(data, out):
    f, t, w, lag, test, block, err, stress, regions, comparisons = out
    law = curvature(t)
    print("sector t N used residual_ppm shift_min corr amplitude_ratio rival_min corr")
    for name, m in zip(IDS, f, strict=True):
        print(
            name,
            m.time.mean(),
            len(m.time),
            sum(m.ok),
            np.std(m.resid[m.ok]),
            align(f[0].z, m.z, full=True),
        )
    for k, a in zip(VARIANTS, comparisons, strict=True):
        print(k, a.round(4))
    print("jackknife", block, "working", err, "stress", stress)
    print("anchor weights", w, "phase advance from linear reference", lag)
    print(
        "forecasts", -w[1] * lag[1], law - w[1] * lag[1], "observed minus steady", test
    )
    print("local checks", regions)
    print(
        "effective seconds/year, sharp, registered error, stress, forecast",
        effective(t, np.array([test[0], -err[0], -stress, law])),
    )
    print(
        "forecast departure, nominal/stress",
        (law - test[0]) / np.hypot([err[0], stress], 0.32),
    )
    for h in [False, True]:
        pred = (historic(t, h) - (t - M) / P) * MIN
        print(
            "earlier orthogonal model, quartic", h, (pred - pred[0]).round(4), w @ pred
        )
    for key, delta in [("p", 0.000002), ("d", 0.04e-8), ("e", 0.12e-12), ("m", 0.005)]:
        conf = {"p": P, "d": P1, "e": P2, "m": M}
        conf[key] += delta
        raw = (
            (t - conf["m"]) / conf["p"]
            - (t - M) / P
            + correction(t, **conf)
            - correction(t)
        ) * MIN
        print(
            key,
            "+1 published error, change in curvature and lag",
            curvature(t, **conf) - law,
            raw[1:] - raw[0],
        )
    print("unadjusted law", (correction(t) - correction(t[0])) * MIN)
    alt = interval_period(t, lag[-1, 0])
    print(
        "mean periods first baseline and full", interval_period(t[:2], lag[1, 0]), alt
    )
    print(
        "late direct",
        shifts(f[1].z, f[2].z),
        "P",
        interval_period(t[1:], align(f[1].z, f[2].z)),
    )
    print("early PDC", shifts(*[fit(data[k], col=3).z for k in IDS[:2]]))
    # Check the inferred number of turns using only disjoint stretches of 98.
    tiles = np.split(data["H98"], 1 + np.flatnonzero(np.diff(data["H98"][:, 0]) > 0.3))
    parts = [fit(x) for x in tiles]
    early, late = parts[0], parts[-1]
    # Fit the four short-arc phases without connecting to another season.
    dates = np.array([a.time.mean() for a in parts])
    u = dates - dates.mean()
    factor = -60 * P * u / (u @ u)  # min/day to excess seconds per rotation
    short = factor @ [align(early.z, a.z) for a in parts]
    scale = FLOOR[0] * np.linalg.norm(factor)
    steady = lag[1, 0] / (t[1] - t[0]) * u
    spin = steady + MIN * (correction(dates) -
                           np.diff(correction(t[:2]))[0] / (t[1] - t[0]) * u)
    print("S98 local excess s, working scale, steady, continued", short, scale,
          factor @ steady, factor @ spin)
    np.testing.assert_allclose(
        [short, scale, factor @ steady, factor @ spin], [2.094, 1.733, 1.940, .082], atol=.002
    )
    baseline = late.time.mean() - early.time.mean()
    print("short arc in 98", baseline, "observed", align(early.z, late.z))
    for turn in (-1, 0, 1):
        candidate = interval_period(t[:2], lag[1, 0] + turn * MIN)
        print(
            "extra turn, period, predicted drift min",
            turn,
            candidate,
            baseline * (1 / candidate - 1 / P) * MIN,
        )
    # Retrospective. Split on gaps and recompute the epochs on each side.
    halves = []
    for key in IDS:
        d = data[key]
        edges = 1 + np.flatnonzero(np.diff(d[:, 0]) > 0.3)
        assert len(edges) in (1, 3)
        halves.append(np.split(d, [edges[len(edges) // 2]]))
    for i in (0, 1):
        portion = [fit(h[i]) for h in halves]
        ts = np.array([b.time.mean() for b in portion])
        part = weights(ts) @ variation([b.z for b in portion])
        print(
            "half", i + 1, "epochs, advances, cubic forecast", ts, part, curvature(ts)
        )
    # Matched-template difference on a held-out epoch. Keep BOTH scales free.
    k = np.arange(5, 26)
    for delta in (0.0, law, test[0]):
        shape = f[0].z[k - 1] * np.exp(
            2j * np.pi * k * (-w[1] * lag[1, 0] + delta) / MIN
        )
        b = f[2].z[k - 1]
        scale = (shape.conj() @ b).real / np.linalg.norm(shape) ** 2
        print(
            "advance, 110 RMS mismatch ppm",
            delta,
            np.linalg.norm(b - scale * shape) / np.sqrt(2),
        )
    return out


def projected_limit(b, inv, g):
    """Conservative AU limit, keeping Gaia displacement and parallax correlated."""
    p, j = b[4], inv[4]
    if p <= 5 * np.linalg.norm(j):
        return np.inf
    # At fixed sky direction u maximize (mu + s.dx)/(p + j.dx) over
    # ||dx|| <= 5. The maximum R solves R*p - mu = 5 ||s - R*j||.
    angle = 2 * np.pi * np.arange(128) / 128
    u = np.c_[np.cos(angle), np.sin(angle)]
    mu = u @ (g @ b[5:].reshape(2, 2))
    s = g[0] * inv[5:7] + g[1] * inv[7:9]
    A = p**2 - 25 * (j @ j)
    B = mu * p - 25 * (u @ (s @ j))
    C = mu**2 - 25 * np.sum((u @ (s @ s.T)) * u, axis=1)
    directional = (B + np.sqrt(np.maximum(0, B**2 - A * C))) / A
    # Any vector is at most half an angular step from a tested direction.
    return directional.max() / np.cos(np.pi / 128)


def companion(scans, t, w, observed, stress, sweep=False):
    """Retrospective necessary sky motion for a dark circular light-time rival."""
    from astropy.time import Time
    from scipy.optimize import brentq

    q, pa, par, y, err, _ = scans.T
    yr = (Time(2457000, q, format="jd", scale="tcb").tdb.jd - 2457000 - t[0]) / 365.25
    sky = np.c_[np.cos(np.deg2rad(pa)), np.sin(np.deg2rad(pa))]
    d = np.c_[sky, sky * yr[:, None], par]
    need = (curvature(t) - observed) * 60 / 499.004784

    def solve(a, sig, values=y):
        v = a / sig[:, None]
        inv = np.linalg.pinv(v)
        b = inv @ (values / sig)
        assert np.linalg.matrix_rank(v) == v.shape[1]
        r = values - a @ b
        return b, np.sum((r / sig) ** 2), inv, np.std(r)

    def bound(use, om, g, floor=.25, coupled=False):
        # For any four sky coefficients with cost <= best + 25, the
        # whitened prediction differs from the optimum by at most 5.
        # Apply the pseudoinverse to bound the sky position at quadrature
        # and parallax separately. The two worst shifts need not coincide.
        v = np.c_[d, sky * np.cos(om * yr)[:, None], sky * np.sin(om * yr)[:, None]]
        sig = np.hypot(err, floor)
        b, _, inv, _ = solve(v[use], sig[use], y[use])
        if coupled:
            return projected_limit(b, inv, g)
        s = g[0] * inv[5:7] + g[1] * inv[7:9]
        at90 = np.linalg.norm(g @ b[5:].reshape(2, 2))
        upper = at90 + 5 * np.linalg.norm(s, ord=2)
        low = b[4] - 5 * np.linalg.norm(inv[4])
        return upper / low if low > 0 else np.inf

    b, _c, _, rms = solve(d, np.hypot(err, 0.25))
    print("Gaia passages, parallax mas, RMS mas", len(q), b[4], rms)
    assert len(q) == 62 and 2.42 < b[4] < 2.46 and rms < 0.065
    halves = np.floor(2 * (yr - yr.min()))
    print(
        "circular period yr, required AU, minimum mass, K km/s, allowed AU, largest omitting a half-year"
    )
    rows = []
    for per in (5, 10, 15, 20, 30, 50):
        om = 2 * np.pi / per
        h = w @ np.exp(1j * om * (t - t[0]) / 365.25)
        required = need / abs(h)
        g = np.array([-h.imag, h.real]) / abs(h)
        # A circular orbit has equal-length orthogonal radius vectors
        # a quarter turn apart. If one has radial component D, the
        # other's sky projection must be at least |D|.
        m2 = brentq(
            lambda m, per=per, required=required: (
                m**3 * per**2 / (m + 8.3) ** 2 - required**3
            ),
            0,
            100,
        )
        result = [
            per,
            required,
            m2,
            29.785 * required / per,
            bound(np.ones(len(q), bool), om, g),
            max(bound(halves != j, om, g) for j in np.unique(halves)),
        ]
        print(np.round(result, 4))
        rows.append(result)
    if sweep:
        periods = np.arange(50, 1501) / 50
        gap = curvature(t) - observed
        for floor in (.25, .35, .50):
            limits = []
            for per in periods:
                om = 2 * np.pi / per
                h = w @ np.exp(1j * om * (t - t[0]) / 365.25)
                g = np.array([-h.imag, h.real]) / abs(h)
                allowed = max(
                    bound(halves != j, om, g, floor, True)
                    for j in [-1, *np.unique(halves)]
                )
                limits.append(allowed * abs(h) * 499.004784 / 60)
            limits = np.asarray(limits)
            print("Gaia floor mas", floor, "5 yr allowed minutes", limits[200])
            reduced = gap - 2 * np.hypot(stress, .32)
            for target in (gap, reduced):
                k = np.flatnonzero(limits < target)
                spans = np.split(k, np.where(np.diff(k) > 1)[0] + 1)
                print("Delay min", target, "incompatible grid runs in years",
                      [(float(periods[a[0]]), float(periods[a[-1]])) for a in spans if len(a)])
            if floor == .25:
                assert (limits[(periods >= 1.04) & (periods <= 9.72)] < gap).all()
                assert (limits[(periods >= 2.44) & (periods <= 6.64)] < reduced).all()
            assert abs(limits[200] - {.25: 3.901, .35: 5.289, .50: 7.772}[floor]) < .005
    return np.array(rows)
