"""Cache-free checks. Run from any directory. No network or archive imports."""

import hashlib, json
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose
from sky import Plate, visits, size, blind, field_trials, K, LIGHT, P, T0, YR
from joint import (
    ROOT,
    ground,
    Clock,
    Joint,
    han,
    extreme,
    pulley,
    bav,
    physical,
    forecasts,
    clock_envelope,
    search_pair,
    sensitivity,
    campaign_checks,
    predictions,
)
from eclipses import tess_points, add_tess, benchmark, calibrate, egress, Curve
from tests_sky import (
    alternatives,
    stress,
    boxes,
    amplitude_limit,
    joint_distance,
    false_exclusion,
    blocks,
)

DIGEST = {
    "literature.csv": "82a26730b908904b13d4ef91ebbba42d2fe719ceb1712ebfe65a409ec20ec655",
    "transits.csv": "f57365c10f56f04a0898c6f82f3846104a15881133e18b782c419670df02a929",
    "comparison.csv.gz": "e90f57e0d9dfdb9e8b20cef904db9bbe814521e014fcb6a966e0e5ca70ededdf",
    "contacts.csv.gz": "63d1b1eb6611a5ae85519dda202bc1051be6fe71f5a0297ae7ca7fa4b611903b",
    "windows.npz": "b4c8e2dfc2f5fae44b55d5f32b392eba20302c10fafb9f3e75181b91df2d830e",
}


def check(x, y, t=0.02):
    assert_allclose(x, y, rtol=0.0, atol=t)


def read():
    for name, digest in DIGEST.items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Input mismatch: " + name)
    df = pd.read_csv(ROOT / "transits.csv", dtype={"source_id": str, "transit_id": str})
    assert df.source_id.unique().tolist() == ["1550299304833675392"]
    assert len(df) == 143 and df.transit_id.is_unique
    s = Plate(visits(df))
    assert len(s.d) == 136 and s.d.n.sum() == 1194
    z = np.load(ROOT / "windows.npz", allow_pickle=False)
    f = tess_points(z)
    d = ground()
    g = add_tess(d, f)
    g.loc[g.src == "TESS", "curvature"] = f.loc[f.dt == 120, "curvature"].to_numpy()
    return s, z, f, d, g


def controls(z):
    d = pd.read_csv(
        ROOT / "comparison.csv.gz", dtype={"source_id": str, "transit_id": str}
    )
    field = dict(list(d.groupby("source_id", sort=False)))
    for k, p, axis in [
        ("4373465352415301632", 185.387, 2.7),
        ("1457486023639239296", 571.3, 0.279),
    ]:
        best = blind(field.pop(k))[0]
        print("Benchmark Gaia", k, best)
        assert abs(best[1] / p - 1) < 0.05 and abs(best[3] / axis - 1) < 0.3
    assert len(field) == 48
    q = field_trials(field)
    print(q.to_string(index=False))
    check([sum(q.gain >= 25), *q.iloc[:, -4:].sum()], [2, 3072, 2908, 2874, 13], 0)
    wd = []
    for h in json.loads(str(z["manifest"])):
        k = h["label"]
        if k.startswith("wd"):
            result = benchmark(z[k], round(h["cadence"]))
            print("Transit check", k, np.round(result, 3))
            wd.append(result[1])
    assert len(wd) == 4 and max(abs(np.array(wd))) < 15


def sky_checks(s):
    stats = stress(s.d)
    print("Gaia sensitivity", stats.round(4).to_string(), sep="\n")
    inner = Plate(s.d, binary=False, scatter=s.scatter).cost - s.cost
    check(
        [s.plx, s.cost, size(s.param[5:])[0], inner, s.free()[0]],
        [32.784, 77.137, 0.149, 33.481, 2.607],
        0.002,
    )
    g = stats.loc[stats.index.str.startswith("omit"), "delta"]
    check(
        [stats.delta.primary, stats.delta.double, stats.delta.AGIS, g.min(), g.max()],
        [412.371, 133.5, 491.57, 266.61, 379.98],
    )
    check(joint_distance(s), [408.987, 32.653])
    shared = dict(blocks(s))
    print("Correlated 0.1 mas offsets", shared)
    check([shared["day"][0], shared["semester"][0]], [202.21, 248.96], 0.05)
    fp = false_exclusion(s)
    print("True-companion tests", fp)
    assert np.all(fp[:, 2] == 4096) and not fp[:, [3, 5]].any()
    limits = [amplitude_limit(a) for a in [s, alternatives(s.d)["double"]]]
    print("25-cost crossing in seconds", limits)
    check(limits, [8.279, 12.951])
    for opts, v in [
        ((1,), 71.06),
        ((2,), 15.20),
        ((0, True, True), 39.22),
        ((2, True, True), 25.01),
        ((2, True, False), 5.90),
    ]:
        fit = boxes(s, *opts)
        print("Timing box", opts, np.round(fit, 4))
        check(fit[0], v, 0.04)


def timing(z, f, d):
    print(
        "Eclipse center shifts in seconds", f.round(4).to_string(index=False), sep="\n"
    )
    check(f.n, [17, 11, 22, 26, 50, 27], 0)
    check(f.center, [-230.73, -242.40, -245.97, -287.58, -291.98, -356.24], 0.04)
    check(f.curvature, [-234.99, -245.58, -249.11, -293.44, -293.92, -364.65], 0.06)
    v = f[f.dt == 120]
    n = v.cycle.to_numpy()
    assert len(d) == 58 and len(ground(True)) == 166 and len(d[d.cycle <= 13999]) == 39
    for k in (1, 2):
        y = han(n, k)
        stress = (v.center - y) / np.hypot(v.error, extreme(n, k))
        print("Han", k, y, "in stress units", stress.to_numpy())
        assert (abs(stress) > 3).all() if k == 1 else (abs(stress) < 1).all()
    print("Pulley Eq. 6", pulley(n))
    rows = list(forecasts(d, f))
    for r in rows:
        print("2017 cutoff", r)
    check([r["rms_tess"] for r in rows], [64.33, 7.52, 52.92], 0.08)
    check(rows[1]["rms_later"], 9.8, 0.1)
    print("Shape grid", clock_envelope(d, f))
    print("Dufour timing stress", bav())
    check(bav()[1], [86.96, -350.59, -363.25])
    trials = calibrate(z)
    print("Quadrature injections", trials.round(3))
    assert np.max(abs(trials[:, 2])) < 0.1
    check([abs(trials[:, i]).max() for i in (5, 6)], [9.72, 5.19], 0.08)
    for sector in v.sector:
        rms = []
        for order in [1, 2]:
            m = Curve(z[f"de{sector}_120"], 120, order)
            rms.append(float(np.std(m.residual(m.fit()))))
        print("S", sector, "rms", rms)
        assert rms[1] < rms[0]
    a, r = egress(pd.read_csv(ROOT / "contacts.csv.gz", dtype={"transit": str}))
    print("Gaia contact ranges", a.min(axis=0), a.max(axis=0), a[13], a[40])
    check(a[[13, 40], 4], [-164.75, -164.25], 0.3)
    assert (abs(r[:, 4]) > abs(r[r[:, 2] == 14536, 4][0])).sum() == 4


def families(s, g):
    for order, cap, lo, hi in [
        (2, 0, 8, 40),
        (2, 0.3, 8, 40),
        (2, 0.6, 8, 40),
        (2, 0.8, 8, 60),
        (2, 0, 23.1, 23.1),
        (1, 0, 8, 40),
        (1, 0.6, 8, 40),
        (1, 0.8, 8, 60),
    ]:
        a, b = search_pair(g, s, order, cap, (lo, hi), seeds=(348, 2096, 34777))
        info = physical(Joint(Clock(g, order), s), b)
        yield order, cap, lo, a, b, info


def physical_checks(s, g):
    expect = [
        (94.31, 245.12),
        (93.53, 153.81),
        (93.53, 118.06),
        (93.53, 106.34),
        (201.30, 333.39),
        (201.04, 379.48),
        (119.67, 254.49),
        (111.15, 196.32),
    ]
    for (order, cap, lo, a, b, phys), pair in zip(families(s, g), expect, strict=True):
        print("order, e cap, P lower bound", order, cap, lo)
        for item in (a, b, phys):
            print({k: float(v) for k, v in item.items()})
        check([a["cost"], b["cost"]], pair, 0.14)
        if order == 2 and cap in (0.6, 0.8):
            assert b["e"] > cap - 0.001 and abs(b["sky"]) < 1.0
    print("Removing sources or changing error scales")
    rows = list(sensitivity(g, s))
    assert len(rows) == 36
    for row in rows:
        print(row[0], np.round(row[1:], 3))
        if row[0] == "no Han" and row[1] == 2:
            assert row[5] < 0
        if row[0] == "errors x2" and row[1] == 2 and row[2] == 0:
            assert row[5] > 40
    print("Illustrative timing paths in seconds, Jan 2025–28")
    for row in predictions(g, s):
        print(row[0], np.round(row[1:], 2))


if __name__ == "__main__":
    np.set_printoptions(precision=4)
    s, z, f, d, g = read()
    controls(z)
    sky_checks(s)
    timing(z, f, d)
    assert (
        sum(z[t].shape[1] for t in z.files if t.startswith("de") and t.endswith("_120"))
        == 6095
    )
    check(Clock(g, 2).cost, 475.22)
    print(
        "Season deletion: rms without/with wave, circular penalty, spread. Shared offsets: costs, penalty, spread."
    )
    a = list(campaign_checks(d, f, g, s))
    for tag, *r in a:
        print(tag, np.round(r, 3))
    years = np.array([r[1:] for r in a if r[0].startswith("Han")])
    assert len(years) == 8 and (years[:, 1] < years[:, 0]).all()
    check(
        [years[:, 1].min(), years[:, 1].max(), years[:, 2].min(), years[:, 2].max()],
        [4.126, 19.132, 104.11, 153.36],
        0.08,
    )
    check([r[3] for r in a[-2:]], [88.18, 14.53], 0.08)
    physical_checks(s, g)
    print(
        "PASS | Gaia orbit tests, 48 field comparisons, timing controls, ground and five TESS sectors, joint fits and omission tests"
    )
