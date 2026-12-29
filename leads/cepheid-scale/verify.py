"""Cache-free checks and exports. Run in this directory."""

import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import orbit as o
from scipy.optimize import brentq

DIGEST = "51cb74ad3c7f4ea4aee731d1135f132bb242dd11a777ce9b4b410a334cffc421"


def near(v, expected, tol=0.006):
    np.testing.assert_allclose(v, expected, atol=tol, rtol=0)


def load():
    f = Path(__file__).with_name("evidence.npz")
    assert sha256(f.read_bytes()).hexdigest() == DIGEST
    with np.load(f, allow_pickle=False) as raw:
        a = dict(raw)
    meta = json.loads(str(a.pop("meta")))
    assert len(meta["download_sha256"]) == 28
    assert meta["vari_orbit_null"]
    extra = meta["extra"]
    assert all(not v for k,v in extra.items() if k != "rvs_two_body_orbit")
    lia = extra["rvs_two_body_orbit"][0]
    near([lia["semi_amplitude_primary"],lia["semi_amplitude_primary_error"]],[25.306,.318])
    prior = meta["prior"][0]
    assert prior["flag"]=="M" and prior["combination_method"]=="ORBITAL_M1"
    near([prior[k] for k in ["fluxratio_lower","fluxratio_upper","m2_lower","m2_upper"]],[0,.34,2.81,7.14])
    assert meta["ids"]["FN"] == "5307761545524640256"
    assert len(meta["controls"]) == len(set(d["source_id"] for d in meta["controls"])) == 24
    return a, meta


def ledger(meta, c, t, dest):
    with dest.open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "source_id",
                "G",
                "BP_RP",
                "transits",
                "gain",
                "remaining_chi2",
                "fraction_removed",
                "blind_gain",
                "n_within_10deg_of_14",
                "dr4_solution",
                "dr4_period_days",
                "ipd_multi_peak_percent",
            ]
        )
        checks = meta["field_check"]
        nss = {d["source_id"]: d for d in checks["c_nss"] + checks["c_acc"]}
        src = {d["source_id"]: d for d in checks["c_src"]}
        for j, q in enumerate(meta["controls"]):
            sid = q["source_id"]
            n = nss.get(sid, {})
            _, cnt, g, r, peak = c[j]
            writer.writerow(
                [
                    sid,
                    f"{q['phot_g_mean_mag']:.4f}",
                    f"{q['bp_rp']:.4f}",
                    int(cnt),
                    f"{g:.2f}",
                    f"{r:.2f}",
                    f"{g / (g + r):.5f}",
                    f"{peak:.2f}",
                    sum(abs(t[j * 14 : j * 14 + 14, 2]) < 10),
                    n.get("solution_type", ""),
                    round(n["period"], 3) if "period" in n else "",
                    src[sid]["ipd_frac_multi_peak"],
                ]
            )


def verify(args):
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    a, meta = load()

    def detail(*v):
        if args.details:
            print(*v)

    for k, expected in {"V1334": (103, 125.05), "SU": (116, 80.38), "V350": (53, 52.67)}.items():
        b = o.read(a[k], k)
        z = o.fit_orbit(b, o.phase(b, k))[0]
        all_ = o.read(a[k], k, True)
        assert len(b) == expected[0]
        near(z[3], expected[1])
        assert abs(z[3] - o.TILTS[k]) < 4.34
        detail(k, "blind P", o.scan(b)[0], "fit", z, "all", o.fit_orbit(all_, o.phase(all_, k))[0])
    x = o.read(a["FN"], "FN")
    assert len(x) == 89 and len(a["FN"]) == 104 and np.all(x[:, 10] > 0)
    assert (x[:, 9] == 0).all()
    W = o.phase(x, "FN")
    # Known noiseless tracks on both poles and a 180 degree node wrap.
    for inc in (57.0, 90.0, 124.0):
        fake = x.copy()
        fake[:, 3] = o.shape(W, [0, 0, 0.41, inc, 261.0]) + o.plate(x) @ np.r_[2, -3, 4, 1, 0.39]
        near(o.fit_case(fake)[:5], [0, 0.39, 0.41, inc, 261], 1.0e-4)
    z = o.fit_case(x)
    near(z, [41.492, 0.37276, 0.39896, 62.874, 209.899, 828.045], 0.001)
    free = o.orient(x, o.elements(*o.SPEC["FN"]))
    near(free, [40.304, 0.3721, 0.3986, 63.139])
    near(o.scan(x)[0], 474.68, 0.01)
    near(o.scan(o.read(a["FN"], "FN", True))[0], 472.29, 0.01)
    for d in np.array_split(x, 2):
        detail("half", o.fit_case(d))
    rows = o.tests(a["FN"])
    near(
        [r[3] for r in rows.values()],
        [62.874, 63.305, 63.426, 63.184, 63.911, 64.023, 62.884, 62.884, 62.874, 63.957],
    )
    for name, row in rows.items():
        detail(name, row)
    cov, j, d = o.errors(x)
    near([np.sqrt(cov[2, 2]), j[0][3], d[0][3], o.perturb(x)[3]], [2.539, 1.581, 2.000, 0.042])
    detail("formal", np.sqrt(cov.diagonal()), "semester", j[0], j[1][:, 3], "day", d[0])
    near(o.signs(x), [2048, 1, 829.234, 828.173])
    c, t = o.calibration(a, meta)
    assert np.all(np.isfinite(c))
    assert np.array_equal(np.where(c[:, 2] > z[5])[0], [20, 23])
    near(c[[20, 23], 2], [917.19, 1542.57], 0.02)
    assert (c[:, 2] > 25).sum() == 4 and (t[:, 3] > 25).sum() == 336
    assert (abs(t[:, 2]) < 10).sum() == 299
    assert set(np.unique(np.where(abs(t[:, 2]) >= 10)[0] // 14)) == {2, 7, 20, 23}
    near(np.percentile(t[:, 2], [16, 50, 84]), [-2.08, 0.03, 2.61], 0.02)
    detail("injection errors", np.percentile(t[:, 2], [0, 16, 50, 84, 100]))
    for k in [20, 23]:
        for incl in (False, True):
            sub = o.read(a[f"field{k}"], "FN", incl)
            detail(k, incl, len(sub), o.scan(sub), o.fit_case(sub))
    non_single = {r["source_id"] for r in meta["field_check"]["c_nss"]}
    assert {meta["controls"][j]["source_id"] for j in np.flatnonzero(c[:, 2] > 25)} == non_single
    near(max(c[:, 2] / (c[:, 2] + c[:, 3])), 0.335, 0.001)
    near(o.scan(o.read(a["field23"], "FN"))[0], 472.29, 0.01)
    near(o.scan(o.read(a["field23"], "FN", True))[0], 1436.78, 0.02)
    if args.table:
        ledger(meta, c, t, args.table)
    tab = next(r for r in meta["orbits"] if r["source_id"] == meta["ids"]["FN"])
    assert tab["flags"] == sum(1 << k for k in (49,54,55))
    bias = next(r for r in meta["sources"] if r["source_id"] == meta["ids"]["FN"])[
        "tentative_parallax_bias"
    ]
    near(bias, -0.060009, 0.00001)
    near([tab["period"], tab["inclination"]], [472.538, 63.723])
    near([o.masses(tab["inclination"], m) for m in (3.744, 4.09)], [5.155, 6.071])
    near([o.masses(z[3], m) for m in (3.744, 3.89, 4.09, 4.31)], [5.056, 5.430, 5.958, 6.560])
    prior = meta["prior"][0]
    q = brentq(lambda m: o.masses(z[3], m) - prior["m1"], 1, 8)
    near(q, 3.530)
    from itertools import product

    dates = o.extrema()
    lohi = np.array(
        [
            o.extrema(
                *(
                    np.array([471.793425, 0.218, 42.07, 2456407.87])
                    + np.array([0.06, 0.001, 0.21, 0.36]) * s
                )
            )
            for s in product([-1, 1], repeat=4)
        ]
    )
    near(dates, [2461561.92185, 2461753.52340], 0.0001)
    near(np.max(abs(lohi - dates), axis=0), [1.284, 1.533])
    detail(
        "JD extrema and largest one-error corner displacement",
        dates,
        np.max(abs(lohi - dates), axis=0),
    )
    for i in [z[3], tab["inclination"], z[3] - 4.34, z[3] + 4.34]:
        detail("K2 model predictions", i, [o.companion_speed(i, m) for m in [prior["m1"], 6.40]])
    near([o.companion_speed(z[3], m) for m in [prior["m1"], 6.4]], [28.092, 32.972])
    near([o.companion_speed(tab["inclination"], m) for m in [prior["m1"], 6.4]], [28.389, 33.309])
    # How well do we actually need to measure the hot star at the two extrema?
    k2 = 21.908 * o.masses(z[3]) / 4.09
    swing_delta = 2*(k2 - 21.908*o.masses(z[3], 3.744)/3.744)
    budget = o.mass_budget(z[3], np.sqrt(cov[2, 2]), k2)
    near([swing_delta, *budget], [4.654, 0.0681, 1.512], 0.001)
    assert np.isnan(o.mass_budget(z[3], 4.34, k2)[1])
    counts, floor = o.velocity_floor(a)
    near([a["uv_flux"][10]*1e15, counts[10]], [5.557, 2.343])
    near(floor[2:4], [[1.195, 1.236, 1.274], [2.802, 2.896, 2.986]])
    assert np.all(np.diff(floor, axis=0) > 0)
    detail("Difference in UV swings, tilt fraction, per-epoch goal", swing_delta, *budget)
    detail("Ideal E140M counts/pixel by band", counts, "velocity errors (km/s)", floor)
    for dd in [-10.0, 0.0, 10.0]:
        detail("quadrature velocities per unit K", dd, o.rvterms(dates - 2400000 + dd)[:, 0])
    for period in [471.793425, 365.25, 235.89671, 943.58685, 463.6985]:
        detail("circular", period, o.orient(x, o.elements(period, 0, 0, 57936.875))[0])
    detail("Gaia M1 implies M2, T", q, 10 ** ((np.log10(q) + 5.92) / 1.56))
    dist = o.spread(x, bias)
    for k, v in dist.items():
        detail(k, v)
    near(dist["mass 15391"], [4.83, 5.93, 7.26], 0.025)
    near(dist["mass 14535"], [4.12, 5.03, 6.12], 0.025)
    near([o.infer(z), o.infer(z, bias)], [-0.0111, 0.0470], 0.00015)
    for correction in [0, 0.045, -bias, 0.075, 0.123]:
        detail(
            "K forecast, correction",
            correction,
            [float(o.forecast(x, b, correction)) for b in (0, 0.04, 0.07, 0.10)],
        )
    near([o.forecast(x, b, -bias) for b in (0.04, 0.07, 0.10)], [21.62, 23.12, 24.54], 0.015)
    rv = a["rv"]
    assert rv.shape == (32, 3)
    near(o.vfit(rv)[0], [21.987, -0.111, 22.856, 4050.137, 22.974], 0.01)
    u = o.jack(rv, lambda r: o.vfit(r)[0])
    near(u[0][:2], [0.410, 0.904])
    near(1 / meta["photometry"][0]["fund_freq1"], o.G_PERIOD, 1.0e-8)
    for h in range(2, 7):
        detail("RVS", h, o.vfit(rv, h=h)[0])
    for p in [5.32395682, o.G_PERIOD]:
        detail("pulsation", p, o.vfit(rv, p)[0])
    rms = np.mean((o.predict_rv(rv) - rv[:, 1]) ** 2, axis=1) ** 0.5
    near(rms, [1.567, 21.973, 43.675])
    detail("RV prediction rms", rms)
    if args.figure:
        from figure import draw

        draw(args.figure, x, rv, c, prior)
    print("PASS — 3 benchmarks, 89 FN Vel scans, 32 velocities, 24 controls, 336 injections.")
    print("Frozen control gate FAILED (2 higher scores). Conditional masses only.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--details", action="store_true")
    p.add_argument("--table", type=Path)
    p.add_argument("--figure", type=Path)
    verify(p.parse_args())
