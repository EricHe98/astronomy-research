"""Offline scientific replay. Run with normal Python (assertions enabled)."""

import numpy as np, pandas as pd
from sky import ROOT, YEAR, read, scan, phi
from motion import Orbit, L2, L1, BROWN, apparent, companion, fmass
import calibrate as cal
import forecast as fc
import history as hist
import pulse
import rivals as rv


def close(a, b, tol=0.01):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def controls():
    standards = read("standards")
    for k, d in standards.groupby("source_id"):
        if k.startswith("23"):
            h = pd.read_csv(ROOT / "standard-hip.csv")
            assert len(h) == 95 and h.accepted.sum() == 94
            m = Orbit(d, h[h.accepted], BROWN)
            a = m.describe(m.fit(), 0.82)
            print("HD 4747", a.round(4))
            close([a[2], a[5] * 1047.35], [49.52, 66.22], 0.08)
        else:
            target = 509.6 if k.startswith("12") else 2117.3
            x = scan(d)[0]
            print("period scan", k, x.round(4))
            assert abs(x[1] / target - 1) < 0.1
    d = cal.trials()
    assert set(d.source_id) == set(
        pd.read_csv(ROOT / "matches.csv", dtype=str).source_id
    )
    assert len(d) == d.used.sum() == 64 and d.n.sum() == 5563
    cal.print_tests(d)
    limit = max(9, d.null.max())
    close(limit, 13.403)
    assert ((d.low > limit).sum(), (d.high > limit).sum()) == (62, 64)
    assert d.low_mass.max() < 1 < d.high_mass.min()
    assert (d.low_flip.sum(), d.high_flip.sum()) == (12, 2)
    floor = fc.calibration_floor(d)
    close(floor, 2.913)
    return limit, floor


def positions(d, u, floor, limit):
    frozen = pd.read_csv(ROOT / "prediction.csv", dtype={"fixed": str})
    fresh = fc.forecast(d)
    pd.testing.assert_frame_equal(frozen, fresh, check_exact=False, atol=0.003, rtol=0)
    a = (
        fresh[(fresh.timing == "L2") & (fresh.fixed == "free")]
        .sort_values("cost")
        .iloc[0]
    )
    gain = a.linear - a.cost
    close([a.hemi, gain, a.east, a.north], [1, 5.63, 14.229, -0.518])
    assert gain < 9 < limit
    print("Gaia gate failed", round(gain, 4), "vs", round(limit, 4))
    obs, err, table = fc.hip_test(d, u, floor)
    print("Hipparcos", obs.round(3), err.round(3))
    print(table.round(3).to_string(index=False))
    close(obs[:2], [15.454, 3.279])
    close(
        table.iloc[0][["residual", "stat", "conservative"]].values.astype(float),
        [4.022, 1.247, 0.819],
    )
    assert table[table.fixed == "1.98"].conservative.min() > 6
    m = Orbit(d, u)
    a = rv.outcome(m)
    close(
        a[[0, 1, 2, 3, 4, 5, 6, -2, -1]],
        [164.758, 79.462, 102.603, 85.109, 1.4927, 0.36779, 4.5735, 89.178, 124.809],
    )
    # Resolve both directions on a denser grid. Individual angles are unstable.
    for hemi in [-1, 1]:
        angles = np.deg2rad(90 + hemi * np.linspace(-70, 0, 351))
        _, g = m.grid(angles, 720)
        assert 0 <= g.min() - m.fit(hemi=hemi)[0] + 1.0e-6 < 0.005
    radius = L2[4] / np.sin(m.fit()[1]) * (0.6 + a[5]) / a[5]
    print(
        "dynamical scales",
        fmass(L2),
        companion(np.pi / 2, 0.55),
        radius,
        radius * (1 - L2[1]),
        radius * (1 + L2[1]),
        3261.56 / a[4],
    )
    close(
        [radius, fmass(L2), companion(np.pi / 2, 0.55)], [8.062, 0.04937, 0.339], 0.001
    )
    t = 51544.5 + YEAR * (np.arange(2018, 2030, 0.01) - 2000)
    sep = (
        np.linalg.norm(apparent(t, L2, *m.fit()[1:3]), axis=1) * a[4] * (1 + 0.6 / a[5])
    )
    print("peak projected separation (mas)", sep.max())
    print(
        "comparison with early vector inference",
        rv.vector_check(),
        rv.vector_check(0.368),
    )
    close(rv.vector_check(), [159.853, 65.153, 10.190, 0.808, 2.949])
    z = rv.unrestricted(d, u)
    print("amplitude and orientation freed", z)
    close(z[[0, 5, 6]], [78.444, 2.959, 0.351])
    for mass, delta in [(1.4, 20.67), (1.98, 31.58)]:
        x = rv.free_mass(m, mass)
        close(x[0] - z[0], delta, 0.03)
        print("free shape, fixed mass", mass, x)
        b, c = [rv.blend_profile(d, u, mass, v) for v in (False, True)]
        print("mean-only vs variable dilution", b, c)
        assert b[0] > 0.4 and b[1] - a[1] < 5 and c[0] < 0.05 and c[1] - a[1] > 80
    print("cubic coefficients, measured and predicted", rv.cubic(d, u))
    close(rv.cubic(d, u)[:, 0], [-0.1283, -0.1572], 0.001)
    from scipy.optimize import brentq

    for floor, top in [(0.25, 0.527), (0.5, 0.685)]:
        test = Orbit(d, u, floor=floor)
        ref = test.fit()[0]
        mass = brentq(lambda v: fc.fit_at(test, v)[0] - ref - 9, 0.41, 0.95)
        print("first high-side cost +9, floor and mass", floor, mass)
        close(mass, top, 0.003)
    print("alternate direction", m.describe(m.fit(hemi=1)))
    print(
        "periastron MJD and RV extremes",
        L2[2] + 2 * L2[0],
        np.percentile(
            rv.radial(np.linspace(L2[2] + L2[0], L2[2] + 2 * L2[0], 4096)), [0, 100]
        ),
    )
    return a


def sensitivities(d, u, a):
    matched = cal.two_missions()
    assert len(matched) == 50 and matched.nh.sum() == 5240
    print(
        "matched controls",
        matched.nlargest(4, "gain").iloc[:, :6].round(3).to_string(index=False),
    )
    assert (
        sum(matched.gain > a[0] - a[1]) == 1
        and matched.loc[matched.gain.idxmax(), "hip"] == 96112
    )
    for label in ["low", "high"]:
        x = matched[[label + s + "_mass" for s in ["p", "n"]]].values
        print("joint injections", label, np.percentile(x, [0, 16, 50, 84, 100]))
        assert x.max() < 1 if label == "low" else x.min() > 1

    # Same fields with a smaller crossing floor. A changed floor cannot
    # rescue a predeclared screen.
    def gain(x):
        m = Orbit(x, floor=0.10)
        return m.zero[0] - m.fit()[0]

    g = gain(d)
    q = [gain(cal.null(s)) for _, s in read("controls").groupby("source_id")]
    print("alternative floor", g, max(q), sum(x > g for x in q))
    assert sum(x > g for x in q) == 2
    checks = rv.stress()
    print(checks.round(4).to_string(index=False))
    assert checks.d14.min() > 24 and checks.m.max() < 0.41
    deletions = rv.blocks_test(d, u)
    print(deletions.round(4).to_string(index=False))
    assert deletions.mind14.min() > 68 and deletions.max_m.max() < 0.39
    box = rv.corners(d, u)
    print("timing grid", box.agg(["min", "max"]).round(4).to_string())
    assert len(box) == 729 and box.d14.min() > 70
    close([box.m.min(), box.m.max()], [0.309, 0.444], 0.001)


def signals(d, u):
    t = pd.read_csv(ROOT / "pulses.csv.gz")
    assert t.groupby("sector").size().tolist() == [15914, 13436]
    print("injection in simulated wave", pulse.simulated())
    close(pulse.simulated()[0], 352.27, 0.05)
    shift, err, *_ = pulse.compare(t)
    close([shift, err], [203.895, 2.517], 0.03)
    for key in ["sap", "pdc"]:
        for h in [6, 12, 18, 24]:
            test = pulse.compare(t, key, h=h)
            print(key, h, test.round(3))
            assert abs(test[0] - shift) < 2
    print("block scale, 18 cycles", pulse.compare(t, groups=18))
    print("model 1", pulse.compare(t, ep=pulse.E1))
    delay = np.diff(
        [pulse.delays(x.mjd.values).mean() * 86400 for _, x in t.groupby("sector")]
    )[0]
    print(
        "published delay change",
        delay,
        "equivalent period change, s",
        (shift - delay) / np.diff(t.groupby("sector").cycle.mean().values)[0],
    )
    close(delay, 351.74)
    maxima = pd.read_csv(ROOT / "maxima.csv")
    assert len(maxima) == 253 and sum(maxima.method == "pg") == 33
    for x in [maxima[maxima.method != "pg"], maxima]:
        for degree in [2, 3]:
            p, cost, e, draws, offset = hist.historical(x, degree)
            print(
                "historical fit",
                len(x),
                degree,
                p.round(4),
                round(cost, 2),
                "TESS forecast",
                round(offset, 3),
                "block error",
                round(e[-1], 3),
            )
            if degree == 2:
                close(offset, 351.01 if len(x) == 220 else 319.42, 0.15)
                close(e[-1], 20.11 if len(x) == 220 else 26.31, 0.2)
        for p, cost in hist.future(x):
            out = rv.outcome(Orbit(d, u, p[-5:]))
            print(
                "with TESS",
                len(x),
                len(p) - 6,
                round(cost, 3),
                p[-5:].round(4),
                out[[5, -1]].round(3),
            )
            assert 0.35 < out[5] < 0.40 and out[-1] > 98
    for h in range(2, 7):
        print("RVS", h, rv.rvs(h).round(3))
    close(rv.rvs(4)[[0, 1, 4, 5]], [34, 1.025, 1.81, 3.96], 0.02)
    for floor in [2.0, 4.0, 6.0]:
        for drop in [False, True]:
            print(
                "between-study scatter stress, km/s",
                floor,
                drop,
                rv.barnes(floor, drop).round(3),
            )
    close(rv.barnes()[:2], [54.99, 34.77])
    close(rv.barnes(drop=True)[:2], [25.37, 23.32])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    d, u = rv.read_inputs()
    assert (len(d), d.n.sum(), d.agis.sum(), len(u)) == (91, 804, 776, 111)
    limit, floor = controls()
    a = positions(d, u, floor, limit)
    sensitivities(d, u, a)
    signals(d, u)
    print(
        "PASS: failed single-mission screen and timing extrapolation retained. A heavy dark companion fits poorly conditional on the long orbit."
    )
