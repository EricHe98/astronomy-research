"""Replay the numerical claims from compact evidence. No network or cache needed."""

import numpy as np
import pandas as pd
from orbit import (
    ROOT,
    TARGET,
    O,
    load,
    select,
    fit,
    period,
    groups,
    model,
    plate,
    plane,
)
from calibrate import stat, resolved, train, inject
from audit import (
    tests,
    sample,
    circles,
    field_check,
    variants,
    completeness,
    adddata,
    scramble,
)
from forecast import freeze, late_test
from detector import evaluate, stressful
from hip import hip_fit
from physical import from_speed, numbers, zero, budget, annual, corrected, ellipse, jack
from colors import contrast, apparent
from velocity import (
    measure,
    prepare,
    weights,
    orbit_compare,
    published_rows,
    ultraviolet,
)


def near(x, y, a=0.00055):
    np.testing.assert_allclose(x, y, atol=a, rtol=0)


def calibration():
    assert resolved() == 53
    bench = load("bench")
    for s, expected, scale in [
        ("HD 9939", 25.2022, 1.4627),
        ("phi Per", 126.3105, 0.7131),
    ]:
        d = select(bench, s)
        p, g = period(d)
        top = p[g.argmax()]
        near(top, expected)
        near(fit(d, s)["axis"], scale)
        assert abs(top / O[s][1] - 1) < 0.02
        print("Benchmark", s, round(top, 5), round(scale, 4))
    pool = pd.read_csv(ROOT / "field.csv", dtype={"source_id": str})
    raw = load("controls")
    assert (
        set(raw.source_id) == set(pool.source_id)
        and len(pool) == 64
        and len(raw) == 6697
    )
    assert sum(raw.n >= 3) == 6330
    assert (raw.groupby("source_id").gate.median() == 4).all()
    c = train()
    near(
        [c.axis.quantile(0.95), c.score.quantile(0.95), c.score.max()],
        [0.4230, 1.8728, 2.9100],
    )
    sim = inject()
    cut = c.axis.quantile(0.95)
    assert [sum(sim[:, j] > cut) for j in (1, 3, 4)] == [1684, 449, 128]
    count, hits = completeness()
    assert count == 64 and hits.sum(axis=0).tolist() == [1070, 642, 995, 0]
    print(
        "Full screen, 32 draws per background and one null per star", hits.sum(axis=0)
    )


def check_sample():
    early = load("early")
    late = load("late")
    assert (
        len(early) == 413
        and len(late) == 211
        and late.mjd.min() >= 58120 > early.mjd.max()
    )
    assert not sample().duplicated(["source_id", "transit_id"]).any()
    tab = pd.read_csv(ROOT / "forecast.csv")
    now = freeze(early)
    assert now.star.equals(tab.star)
    near(now.iloc[:, 1:].values, tab.iloc[:, 1:].values, 1e-7)
    out = tests()
    print(out.round(4).to_string(index=False))
    near(out.alpha, [0.5526, 0.1553, 0.2317, 0.6805, 0.1171, 0.1535])
    near(out.score, [4.9481, 7.2306, 3.1857, 0.6168, 3.2769, 7.4614])
    near(out.late, [9.777, 22.208, 22.062, -7.860, 2.682, 20.612], 0.001)
    near(out.fixed, [44.783, 28.236, 64.072, -351.495, 22.860, 17.570], 0.001)
    assert (out.reverse > 0).all() and (out.min_y > 0).all()
    assert out["tail"].tolist() == [0, 0, 0, 11, 0, 0]
    assert out.flips.tolist() == [1, 0, 4, 1249, 3, 0]
    assert out.holm.iloc[1:].min() > 0.05
    near(out.hip.dropna(), [0.237, -2.231, -0.6304, -1.4249])
    for i, n in enumerate(tab.star):
        g = select(sample(), n)
        unique = g.loc[
            g.agis.groupby(g.mjd.diff().fillna(1).gt(1 / 1440).cumsum()).idxmax().values
        ]
        print(
            "Within a minute, favor larger AGIS count",
            n,
            len(unique),
            round(stat(unique, n)["axis"], 5),
        )
    return tab


def primary(tab):
    d = select(sample(), TARGET)
    raw = load("late")
    t = select(raw, TARGET)
    assert len(d) == 88 and len(t) == 40 and len(np.unique(groups(d))) == 48
    assert (
        d.n.sum() == 778
        and d.agis.sum() == 763
        and (d.gate == 4).all()
        and not d.blend.any()
    )
    assert adddata(d).g_mag.notna().all()
    late = late_test(t, TARGET, tab.iloc[0])
    print("Late fixed-axis costs", late)
    near(
        [late[k] for k in ("prediction", "zero", "reverse")], [55.933, 65.709, 104.246]
    )
    s = stat(d)
    near(
        [
            s[k]
            for k in (
                "par0",
                "par",
                "bias",
                "axis",
                "gain",
                "error",
                "par_group",
                "bias_group",
            )
        ],
        [4.1762, 3.764, 0.4122, 0.5526, 44.4084, 0.1117, 0.0963, 0.0793],
    )
    # Functional checks on sign, units and nuisance invariance.
    y = plate(d) @ np.array([5.0, -3.0, -20.0, 11.0, 3.7]) + 0.64 * model(d)
    sanity = fit(d, y=y)
    near([sanity["par"], sanity["axis"]], [3.7, 0.64], 1e-9)
    rv = annual(d)
    near(rv[146], [146, 0.746, 0.84174])
    near(
        [circles(d, p, free)[1] for p in (359.26, 365.25) for free in [False, True]],
        [75.807, 73.805, 80.799, 77.456],
    )
    p, g = period(d)
    near(p[g.argmax()], 350.69945)
    h = hip_fit(load("hip"), TARGET, tab.axis.iloc[0])
    near(
        [h[k] for k in ("axis", "formal", "chi0", "test", "reversed")],
        [0.3169, 0.3772, 199.873, 199.636, 204.760],
    )
    m = variants()
    n = stressful()
    print(
        pd.concat([m, n.assign(variant="CCD " + n.variant)])[
            [
                "variant",
                "n",
                "axis",
                "error",
                "gain",
                "par0",
                "par",
                "bias",
                "bias_group",
                "bias_year",
                "chi",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
    near(
        m.set_index("variant").loc[
            ["angle", "angle+color", "disk 1", "disk 3"], "axis"
        ],
        [0.3814, 0.3851, 0.5491, 0.5853],
    )
    near(n.axis, [0.607, 0.634, 0.506, 0.407, 0.428])
    table, offsets, within = evaluate()
    near(np.median(offsets[:, :2], axis=0), [0.1067, -0.0463])
    near(within, [0.0254, 0.01315, 0.01834])
    near(table.axis, [0.607, 0.5175, 0.5775, 0.5222, 0.5857, 0.5209])
    c = corrected()
    near(
        [stat(c)["axis"], stat(c)["par"], field_check().score.max()],
        [0.4721, 3.8341, 1.40534],
    )
    assert scramble(c, TARGET) == 0
    a = ellipse(d)
    near(a[0, :5], [358.8837, 59525.2523, 7.4193, 118.7458, 145.5255], 0.001)
    near(jack(a[1:])[[0, 2, 6, 8]], [0.3273, 0.0567, 0.0036, 0.1921], 0.001)
    print(
        "Resolved-only fit and whole-night scatter", a[0].round(4), jack(a[1:]).round(4)
    )
    cats = pd.read_csv(ROOT / "gaia.csv", dtype={"source_id": str})
    q = cats[cats.source_id == O[TARGET][0]].set_index("table")
    near(
        q.loc[
            "nss_two_body_orbit_supp", ["period", "semi_major_axis", "parallax"]
        ].astype(float),
        [359.6634, 0.591, 3.72238],
    )
    near(q.loc["gaia_source", "parallax"], 4.210247)
    near(zero(), 0.051498)
    pars = np.r_[m.par.values, n.par.values] + zero()
    print(
        "Corrected parallax and mass ranges",
        pars.min(),
        pars.max(),
        numbers(pars, 0, 0)[3].min(),
        numbers(pars, 0, 0)[3].max(),
    )
    near([pars.min(), pars.max()], [3.7676, 3.9642])
    near(numbers(s["par0"] + zero(), 0, 0)[3], 5.602, 0.001)
    for a in (d, c):
        r = budget(a, zero())
        print(
            "Axis, raw parallax, bias, pc, ly, AU, total mass, B, q, individual masses and velocities",
            r.round(4),
        )
        for f in [0, 0.01, 0.04]:
            print("G fraction", f, numbers(r[0, 1] + zero(), r[0, 0], f).round(4))
    near(budget(d, zero())[0, [4, 6, 10, 11]], [854.82, 7.620, 0.6432, 4.364], 0.01)


def spectra():
    d = pd.read_csv(ROOT / "rv.csv")
    assert len(d) == 604 and len(prepare(d)) == 308
    n, b, r, j, k, night = weights()
    print(
        "Published selection",
        n,
        b,
        r,
        "season jackknife",
        j,
        "scatter weights",
        k,
        "instrument nights",
        night,
    )
    assert n == 432
    near(b, [-17.3394, -15.2271, 5.10216])
    near(r, [2.9742, 15.7462])
    near([j, k, night], [2.1704, 3.0675, 4.3857])
    near(ultraviolet()[:, 1], [43.3267, 38.0601, 44.1136, 34.5646])
    print("Ultraviolet data with / without the lone anchor", ultraviolet().round(3))
    raw = select(sample(), TARGET)
    geom = ellipse(raw)
    for col in ["wings", "absorption"]:
        a = prepare(d, col, "ccd", True)
        assert len(a) == 170 and a.night.nunique() == 144
        print(col, "leave-season-out", orbit_compare(a))
        for q, o in [(prepare(d, col), False), (a, False), (a, True)]:
            s = measure(q, o)
            print(col, len(q), o, s["k"], s["night"], s["season"])
        near(
            [s["k"], s["season"]], [4.134, 0.647] if col == "wings" else [4.691, 0.662]
        )
        for x, branch in [(raw, "baseline"), (corrected(), "field")]:
            b, e = from_speed(x, s["k"], s["season"], geom)
            print(
                branch,
                col,
                "secondary mass fraction, light fraction, solar masses",
                b.round(5),
                e.round(5),
            )
            centers = {
                ("wings", "baseline"): [0.00555, 0.6094],
                ("wings", "field"): [0.01786, 0.5876],
                ("absorption", "baseline"): [0.01633, 0.6915],
                ("absorption", "field"): [0.02884, 0.6668],
            }
            near(b[1:], centers[col, branch], 0.0001)
            assert 0.019 < e[1] < 0.022 and 0.095 < e[2] < 0.105
        if col == "wings":
            near(
                [row[2] for row in orbit_compare(a)],
                [3.72753, 2.93241, 3.43444, 2.91294, 2.94803],
            )
            for which in [[1, 4], [3], [5, 6], [1, 2, 4, 5, 6]]:
                b = measure(a.loc[a.inst.isin(which)], True)
                print(which, b["k"], max(b["season"], b["night"], b["formal"]))
    s = measure(prepare(published_rows(d), "wings", "plates"))
    near(s["k"], 9.41272)
    x = contrast()
    print(
        "No disk continuum, G fractions and required H disk shares for 4% G",
        x[["light", "KH", "disk", "g4uv"]].agg(["min", "max"]),
    )
    assert len(x) == 108
    rep = x.query("host==20000 and companion==45000")
    near(
        [rep.uv.min(), rep.uv.max(), rep.g4uv.min(), rep.g4uv.max()],
        [0.03641, 0.04037, 0.14505, 0.16040],
        0.00001,
    )
    print(
        "Opposite quadratures (HJD)",
        59524.8 + 2400000 + 359.26 * np.array([5.25, 5.75]),
    )
    near(
        [
            x.light.min(),
            x.light.max(),
            contrast(0.0064).light.min(),
            contrast(0.0113).light.max(),
        ],
        [0.008433, 0.011616, 0.00693, 0.016741],
        0.00001,
    )
    near(
        [x.disk.min(), x.disk.max(), apparent().faint.max()],
        [0.71793, 0.79588, 5.42347],
    )
    print(
        "PASS · six forecasts, controls, orbit alternatives, velocity weights and color scenarios"
    )


if __name__ == "__main__":
    calibration()
    primary(check_sample())
    spectra()
