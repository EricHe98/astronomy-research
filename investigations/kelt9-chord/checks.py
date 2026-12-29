"""Stress tests for KELT-9. No flux-selected removals of transit events."""

from itertools import combinations

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar

from edges import ELEMENTS, events, measure, run, step
from physics import RATE, inject
from stats import compare, season, stats

SECS = (14, 15, 41, 55, 75, 82)
T0, PER, H, _ = ELEMENTS["K"]


def calibrate(data):
    offsets = np.arange(16, 35, 3).tolist() + np.arange(66, 85, 3).tolist()
    trials = inject(data, offsets=np.array(offsets) / 100)
    out = []
    for r in (0.0, RATE):
        for z in offsets:
            sub = {
                ("K", s, i): v
                for (dr, o, s, i), v in trials.items()
                if dr == r and o == z / 100
            }
            st = stats(sub)
            d, e = compare(st, "K")
            base = season(st, "K", [14, 15])[0][1]
            both = all(st["K", s][1][1] < base for s in (75, 82))
            out.append([r, z, len(sub), d[1], e[1], int(both), d[2], e[2], d[3]])
    return np.array(out)


def test_background(v, delta):
    null, signal = np.split(v, 2)
    floor = np.sqrt(np.mean(null[:, 3] ** 2))
    for t, expected in ((null, 0), (signal, 14)):
        e = np.maximum.reduce(
            [
                t[:, 4],
                np.full(len(t), floor),
                abs(t[:, 3] - t[:, 6]),
                abs(t[:, 3] - t[:, 8]),
            ]
        )
        assert np.sum((t[:, 3] < -3 * e) & (t[:, 5] == 1)) == expected
        print(
            "injection",
            t[0, 0],
            "mean, RMS about zero, >3 errors in both-sector direction, as short as observed",
            t[:, 3].mean(),
            np.mean(t[:, 3] ** 2) ** 0.5,
            np.sum((t[:, 3] < -3 * e) & (t[:, 5] == 1)),
            np.sum(t[:, 3] <= delta),
        )
    return floor


def remove_wave(data, period=7.59):
    out = {}
    for key, (t, y, p, lo, hi) in data.items():
        # One 7.59 h sinusoid per 2 orbits. Mask both types of eclipses.
        blocks = np.floor(((t - T0) / PER + 0.5) / 2)
        psi = 2 * np.pi * (t - T0) / PER
        ph = 2 * np.pi * 24 * (t - t[0]) / period
        Z = np.stack(
            [
                np.ones(len(t)),
                np.cos(psi),
                np.sin(psi),
                np.cos(2 * psi),
                np.sin(2 * psi),
                np.sin(ph),
                np.cos(ph),
            ],
            1,
        )
        flux = np.column_stack([y, p])
        for j in np.unique(blocks):
            q = blocks == j
            good = q & (abs(np.sin(psi)) > np.sin(2 * np.pi * 165 / (PER * 1440)))
            if good.sum() < 600:
                continue
            X = np.c_[t[good] - t[good].mean(), Z[good]]
            coef = np.linalg.lstsq(X, flux[good], rcond=None)[0]
            flux[q] -= Z[q, -2:] @ coef[-2:]
        out[key] = (t, *flux.T, lo, hi)
    return out


def fold(data, selected, occ=False):
    blocks = {}
    for key, series in data.items():
        _, s = key
        for i, mid, t, y, p in events(key, series, 0.5 if occ else 0):
            if occ:
                if measure("K", t, p) is None:
                    continue
            elif (*key, i) not in selected:
                continue
            for side in (-1, 1):
                x = side * t - H
                k = abs(x) < 50
                # Separate local intercept for each event, identical rule across epochs.
                blocks.setdefault((s, side), []).append(
                    (x[k], p[k] - np.median(p[k & (x > 23)]))
                )
    return blocks


def pooled(blocks, occ=False):
    # Compare with one empirical 2019 template per limb, or a 10 min half-step at occultation.
    # Free tilt, depth, continuum and edge location at each sector. Fixed shape within a limb.
    result = {}
    for side in (-1, 1):

        def join(rows):
            return np.concatenate([r[0] for r in rows]), np.concatenate(
                [r[1] for r in rows]
            )

        if occ:

            def template(x):
                return step(x, 0.0, 10.0, np.arange(-2, 3) * 0.4)[0]
        else:
            x, y = join(blocks[14, side] + blocks[15, side])
            grid = np.arange(-50, 51, 1.0)
            edges = np.arange(-50.5, 51.0)
            f = gaussian_filter1d(
                np.histogram(x, edges, weights=y)[0], 1.5
            ) / gaussian_filter1d(np.histogram(x, edges)[0].astype(float), 1.5)

            def template(x, grid=grid, f=f):
                return np.interp(x, grid, f)

        def lag(rows):
            x, y = join(rows)
            q = abs(x) < 37
            x, y = x[q], y[q]

            def cost(delay):
                Z = np.stack([np.ones(len(x)), x, template(x - delay)], 1)
                return np.sum((y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]) ** 2)

            fit = minimize_scalar(cost, bounds=(-12, 12), method="bounded")
            assert fit.success
            return fit.x

        for s in SECS:
            rows = blocks[s, side]
            result[s, side] = np.array(
                [lag(rows), lag(rows[: len(rows) // 2]), lag(rows[len(rows) // 2 :])]
            )
    d = {}
    for s in SECS:
        u = result[s, -1] + result[s, 1]
        d["K", s] = (len(blocks[s, 1]), u[0], abs(u[1] - u[2]) / 2)
    return d


def timing_checks(data, x):
    K = {k: v for k, v in data.items() if k[0] == "K"}
    st = stats(x)
    delta, err = compare(st, "K")
    print("2019 vs 2024")
    for pair in [SECS[:2], SECS[-2:]]:
        m, e = season(st, "K", pair)
        print(m[:12].round(3), e[:12].round(3))
    print("change", delta[:12].round(3), err[:12].round(3))
    alt = {}
    for case, args in [
        ("released", {"half": 10}),
        ("narrow", {"window": 40}),
        ("wide", {"window": 60}),
        ("parallel", {"tilt": False}),
        ("fixed", {"half": 10, "fixed": True}),
        ("wave", {}),
    ]:
        r = run(remove_wave(K) if case == "wave" else K, **args)
        d, e = compare(stats(r), "K")
        alt[case] = d[1]
        print(case, len(r), d[[1, 11]].round(4), e[[1, 11]].round(4))
    split = {}
    for key, (t, _, _, lo, hi) in K.items():
        j = np.where(
            (t[:-1] > lo + 0.30 * (hi - lo)) & (t[1:] < lo + 0.70 * (hi - lo))
        )[0]
        i = j[np.argmax(t[j + 1] - t[j])]
        cut = (t[i] + t[i + 1]) / 2
        v = np.array([a for k, a in x.items() if k[:2] == key])
        early, late = [v[q].mean(0) for q in (v[:, 0] < cut, v[:, 0] >= cut)]
        split[key] = (
            len(v),
            0.5 * (early + late),
            np.maximum(abs(early - late) / 2, st[key][2]),
        )
        print(
            "blocks",
            key,
            round((t[i + 1] - t[i]) * 24, 2),
            np.sum(v[:, 0] < cut),
            np.sum(v[:, 0] >= cut),
            early[1].round(3),
            late[1].round(3),
        )
    print("split", [(v[1], v[11]) for v in compare(split, "K")])
    common = compare(pooled(fold(K, x)), "K")
    np.testing.assert_allclose(common, [-3.117, 0.300], atol=0.002)
    print("common template", common)
    refine(K, x)
    occ = pooled(fold(K, x, True), True)
    np.testing.assert_allclose(compare(occ, "K"), [-4.929, 3.219], atol=0.002)
    print("occultation", occ, compare(occ, "K"))
    contrasts = []
    for old in combinations(SECS, 2):
        for new in combinations([a for a in SECS if a not in old], 2):
            contrasts.append(season(st, "K", new)[0][1] - season(st, "K", old)[0][1])
    print("sector orders", sum(u <= delta[1] + 1e-8 for u in contrasts), len(contrasts))
    operational = max(err[1], abs(delta[1] - alt["released"]), abs(delta[1] - delta[11]))
    # The earlier broad wording also admits all alternate local baselines.
    shifts = {k: abs(delta[1] - z) for k, z in alt.items()}
    print("Largest alternate shift", max(shifts, key=shifts.get), max(shifts.values()))
    return operational, max(shifts.values())


def refine(data, primary):
    """Retrospective direct fit to diagnose failures of the capped iteration."""
    from scipy.optimize import least_squares

    out = {}
    costs = []
    for key, stream in data.items():
        for i, mid, t, y, _ in events(key, stream):
            if (*key, i) not in primary:
                continue
            ref = primary[*key, i]
            centers = []
            for j, side in enumerate((-1, 1)):
                x = side * t - H
                good = abs(x) < 50
                x = x[good]
                Y = y[good]

                def design(m, tau, x=x):
                    q = step(x, m, tau, np.arange(-2, 3) * 0.4)[0]
                    return np.stack([np.ones(len(x)), x / 50, q, q * x / 50], axis=1)

                def residual(z, design=design, Y=Y):
                    return (design(*z[:2]) @ z[2:] - Y) / 600

                fits = []
                for m, tau in [(0.0, 19.0), ref[3 + 4 * j : 5 + 4 * j]]:
                    coef = np.linalg.lstsq(design(m, tau), Y, rcond=None)[0]
                    z = np.r_[m, tau, coef]
                    fit = least_squares(
                        residual,
                        z,
                        loss="soft_l1",
                        x_scale="jac",
                        bounds=(
                            [-19, 10.45] + [-np.inf] * 4,
                            [19, 28.5] + [np.inf] * 4,
                        ),
                    )
                    if fit.success:
                        fits.append(fit)
                assert fits
                best = min(fits, key=lambda f: f.cost)
                centers.append(best.x[0])
                costs.append(abs(best.x[0] - ref[3 + 4 * j]))
            out[*key, i] = np.array([mid, 2 * H + sum(centers)])
    print(
        "direct bounded solver",
        [u[1] for u in compare(stats(out), "K")],
        "edge disagreement",
        np.percentile(costs, [50, 95, 100]),
    )


def rivals(st):
    # Descriptive residual sums for six sectors, with one common width fitted.
    # Differences from the sealed run use actual mean dates. These are sensitivities.
    from physics import REFERENCE, trajectory, width

    y = np.array([st["K", s][1][1] for s in SECS])
    sd = np.array([st["K", s][2][1] for s in SECS])
    tt = np.array([st["K", s][1][0] for s in SECS])
    dt = (tt - REFERENCE) / 365.25
    phase = 4.426 + 0.001624 * (tt - 1162.09119) / 1.48111973
    e = 0.00122
    f = 1 + e * np.sin(phase)
    apsidal = width(0.2 * (1 - e**2) / f) * np.sqrt(1 - e**2) / f
    models = {
        "fixed": np.zeros(6),
        "spherical": width(0.2 + RATE * dt),
        "opposite": width(0.2 - RATE * dt),
        "apsidal": apsidal,
        "oblate": np.array([trajectory(z)[0] for z in dt]),
    }
    expected = {
        "fixed": 49.682,
        "spherical": 1.899,
        "opposite": 148.879,
        "apsidal": 37.177,
        "oblate": 1.223,
    }
    for name, model in models.items():
        r = y - model
        r -= np.average(r, weights=1 / sd**2)
        np.testing.assert_allclose(np.sum((r / sd) ** 2), expected[name], atol=0.02)
        print(
            "relative trajectory",
            name,
            "chisq/5",
            np.sum((r / sd) ** 2).round(3),
            "forecast delta",
            round(model[-2:].mean() - model[:2].mean(), 4),
        )
