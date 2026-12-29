"""Replay the pre-recorded comparisons and the explicitly retrospective tests."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from astrometry import (
    CY,
    VP,
    XU,
    catalog,
    clockfit,
    compare_fit,
    contaminant,
    control,
    errors,
    fake,
    fixed_terms,
    forecast,
    inverse,
    luminosity,
    nuisance,
    oldvp,
    physical_profiles,
    refine,
    scramble,
    season_test,
    sem,
)
from clocks import measure, sky_clock, timing
from geometry import (
    AU,
    BH3,
    LIGHT,
    TAU,
    elements,
    fit,
    orient,
    projected,
    scan,
    select,
    sky,
)


def load():
    return json.loads(gzip.decompress(Path(__file__).with_name("scans.json.gz").read_bytes()))


def show(label, *args):
    print(label, *(np.round(a, 4) for a in args))


def check(val, expected, tol=0.05):
    np.testing.assert_allclose(val, expected, atol=tol, rtol=0)


def validate(d):
    def star(k, allccd=False):
        return select(d["gaia"][k][1], k == "VP", allccd)

    for k, rows in d["controls"].items():
        assert len({sid for sid, _ in rows}) == 16 and d["gaia"][k][0] not in [
            sid for sid, _ in rows
        ]
    for k, p in [("BH1", 185.6), ("BH2", 1277.0), ("BH3", 4253.1)]:
        x = star(k)
        v = scan(x)
        show(k, len(x), v)
        if k != "BH3":
            assert abs(v[0] - p) < 0.15 * p
    x = star("BH3")
    w = sky(x, BH3)
    check(fit(x, w)[1][-1], 0.9911, 0.002)
    check(orient(x, BH3)[-1], 110.58, 0.1)
    assert fit(x, sub=-w)[0] > 1e6
    for k, ref in [("CY", CY), ("VP", VP)]:
        x = star(k)
        z = np.array(d["prior"][k])
        show(k + " circular scan, fixed tests", scan(x), clockfit(x, ref))
        assert np.all(x[:, 10] > 0) and len(z) == 1024
        for j, v in enumerate([ref, z]):
            loss, rms, _, _ = forecast(x, v)
            gain = loss[0] - np.median(loss[1:], axis=0)
            show(
                "later visits, RMS no motion vs 16/50/84, draws better, six gains",
                sum(x[:, 0] >= 57902.5),
                rms[0],
                np.percentile(rms[1:], [16, 50, 84]),
                sum(rms[1:] < rms[0]),
                gain,
            )
            if k == "VP":
                assert np.all(gain > 0) and np.all(rms[1:] < rms[0])
            if k == "CY" and j == 1:
                assert sum(rms[1:] < rms[0]) == 441
        controls = [select(m, k == "VP") for s, m in d["controls"][k]]
        h = np.array([control(a, ref) for a in controls])
        assert len(h) == 16
        show(
            "control scale >5 SE before / after injection, later RMS wins",
            sum(h[:, 3] > 5 * h[:, 4]),
            sum(h[:, -1] > 5),
            sum(np.diff(forecast(a, ref)[1])[0] < 0 for a in controls),
        )
        if k == "CY":
            atten = ref.copy()
            atten[6] *= 0.92
            show(
                "0.92 forecast RMS, free projection Xiao and Xu",
                forecast(x, atten)[1],
                orient(x, ref),
                orient(x, XU),
            )
            cyfields = controls
        else:
            a = sky(x, VP)
            gain = fit(x, np.c_[a, fixed_terms(x)])
            scale = np.array(
                [fit(x[sem(x) != j], a[sem(x) != j])[1][-1] for j in np.unique(sem(x))]
            )
            show(
                "VP leave-half-year scale range, blend chi and scale",
                scale.min(),
                scale.max(),
                gain[0],
                gain[1][5:],
            )
            check([scale.min(), scale.max()], [0.830, 1.078], 0.005)
            old = elements(
                5.47 * 365.25,
                0.45,
                -63,
                28213,
                90,
                0,
                3.14 * TAU * AU / (5.47 * 365.25 * (1 - 0.45**2) ** 0.5),
                2.4,
            )
            show(
                "Qian fixed-template 5 SE injections",
                sum(control(a, old)[-1] > 5 for a in controls),
            )
            tests = oldvp(x)
            show("VP fixed blend only, Qian, Li and angles, then Li with dilution", *tests)
            assert tests[1] > 250 and tests[3] < 175 and max(tests[5]) < 180
    x = star("CY")
    v, z, q, r = compare_fit(x)
    show("CY chi, P,e,Tp,w,i,node,plx,a96,lambda,projected AU,mass,fraction", v)
    check(
        v,
        [
            17.566,
            1988.586,
            0.41827,
            58080.390,
            91.632,
            83.217,
            276.194,
            3.0553,
            3.2798,
            0.18760,
            1.26593,
            0.66881,
            0.05107,
        ],
        0.015,
    )
    check(v[-1], 0.05107, 0.0001)
    # Round trip catches an ascending-node or SVD sign flip.
    check(fit(x, sub=sky(x, q) * (1 - z[3] * inverse(x)) / (1 + z[3]))[0], v[0], 1.0e-7)
    assert len(x) == 64
    cat = catalog()
    row = next(r for r in d["aux"]["nss"] if r["solution_type"] == "VIMO")
    check(float(row["period"]), cat[0], 1.0e-6)
    c = fit(x, sub=sky(x, cat) * (1 - float(row["flux_factor_cms_vim"]) * 360926 / x[:, 10]))[0]
    show("Superseded DR4 VIMO fixed, projected s", c, projected(q) * LIGHT)
    s = d["supplementary"]
    old = next(t for t in s["nss_two_body_orbit"] if t["source_id"] == d["gaia"]["CY"][0])
    (new,) = s["nss_two_body_orbit_supp"]
    assert new["solution_type"] == "Orbital" and new["source_id"] == old["source_id"]
    check([float(t["astrometric_n_good_obs_al"]) for t in (old, new)], [523, 477])
    assert s["nss_acceleration_astro_supp"][0]["solution_type"] == "JerkColour"
    mass = s["nss_masses"][0]
    assert mass["combination_method"] == "VIMO_M2"
    check(float(s["nss_masses_supp"][0]["fluxratio_upper"]), 0.75, 0.001)
    ratio = float(mass["fluxratio"])
    show("original fraction at F96", ratio / (1 + ratio) * 360926 / np.percentile(x[:, 10], 96))
    for key, rows in s["filters"].items():
        a = select(rows)
        b = refine(a, z)[0]
        assert 0.047 < b[-1] < 0.051 and 25 < refine(a, z, fixed=0.0)[0][0] - b[0] < 36
        show(
            "supp filter nCCD nvis chi gain light " + key,
            sum(a[:, 5]),
            len(a),
            b[0],
            refine(a, z, fixed=0.0)[0][0] - b[0],
            b[-1],
        )
        for floor in (0.045, 0.09):
            base, costs = physical_profiles(a, z, d["aux"], floor)
            show("corrected", int(key), floor)
            show("free chi, rescaled inner, tertiary, light, M_G, dwarf M_G", base)
            show("fixed then rescaled M12, UV / MS / MS+A_G, delta chi, M12, M3, light", costs)
            check(base[1:4], [1.19, 0.60, 0.051], 0.004)
            assert 0.70 < base[5] - base[4] < 0.74
            assert 0.012 < costs[0, 3] < 0.0125
            if floor == 0.045:
                expected = ([19.63, 0.40, 3.80, 20.00, 18.70, 22.95] if key == "3"
                            else [17.08, 0.46, 3.87, 17.41, 16.13, 20.02])
                check(costs[:, 0], expected, 0.03)
            else:
                assert costs[0, 0] > 6 and costs[1, 0] < 0.2 and costs[4, 0] > 5
    blend = contaminant(x, z)
    show("fixed source chi, fraction, offset mas", *blend)
    check(blend, [17.1335, 0.1527, 0.2592], 0.001)
    check(blend[1], 0.1527, 0.0002)
    show("at 1.1 mas, one unrelated Gaia source inside 21.6 arcsec", (1.1 / 21600) ** 2)
    cv = season_test(x, z, blend=True)[:, 2:].sum(0)
    check(cv, [31.58, 119.02], 0.05)
    show("CV fixed blend with dilution / no dilution", cv)
    for floor in [0, 0.045, 0.09]:
        a = x.copy()
        a[:, 4] = np.sqrt(x[:, 4] ** 2 - 0.045**2 + floor**2)
        b = refine(a, z)[0]
        show("floor, chi, gain, fraction", floor, b[0], refine(a, z, fixed=0.0)[0][0] - b[0], b[-1])
    check(c, 20.008, 0.01)
    show("formal, group jackknife, min, max", *errors(x, z, inverse(x)))
    for name, row in nuisance(x, z).items():
        show(name + " free, dark, difference, fraction", row)
        assert 0.04 < row[-1] < 0.065 and row[2] > 22
    show(
        "broader CCD / robust",
        refine(star("CY", True), z)[0][-1],
        refine(x, z, loss="soft_l1")[0][-1],
    )
    cases = fake(x, z, cat, cyfields)
    show(
        "injected light detection null / signal",
        sum(cases[:, 1] > 25),
        sum((cases[:, 2] > 0) & (cases[:, 3] > 25)),
    )
    assert sum(cases[:, 1] > 25) == 0 and sum((cases[:, 2] > 0) & (cases[:, 3] > 25)) == 12
    g = scramble(x, z)
    b = season_test(x, z)
    show(
        "observed gain / largest rotation, CV totals and wins",
        g[0],
        g[1:].max(),
        b[:, 2:].sum(0),
        sum(b[:, 2] < b[:, 3]),
    )
    assert g[0] > g[1:].max() and sum(b[:, 2] < b[:, 3]) == 10
    m, wd = luminosity(x, z, d["aux"])
    show("inner mass, companion, fraction, G, absolute G", m)
    show("WD mass, H, limiting MG, fraction, matching K and attenuated NUV", wd)
    assert (
        wd[:, 3].max() < 0.011 and wd[:, 5].max() < 15.2 and 17.1 < d["aux"]["uv"]["nuv_mag"] < 17.2
    )
    h = np.array(d["times"]["CY"])
    draws = np.array(d["prior"]["CY"])
    assert len(h) == 360 and len(d["times"]["VP"]) == 66
    assert max(abs(b["recenter_shift"]) for b in d["tess"].values()) < 6
    assert list(d["tess"]) == ["18", "42", "43", "58", "70", "71", "85"]
    e, pred, rms, loss = measure(d["tess"], draws, q, h)
    show("TESS times primary secondary midpoint sigma narrow tilt PDC", e)
    show("Xiao, timing, quadratic, sky ±", pred, rms, loss)
    show(
        "timing-only P/e/m, sky signs chi", timing(h)[1], sky_clock(h, q)[1], sky_clock(h, q, -1)[1]
    )
    check(e[3:, 3], [735.1, 830.8, 786.1, 330.8], 0.15)
    check(pred[3, 3:], [843, 1077, 1039, 583], 0.5)
    check(loss[3], 37.82, 0.02)
    assert (e[3:, 3] < pred[0, 3:]).all() and rms[2] > 3 * rms[0]
    return v, z, q, e


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    d = load()
    results = validate(d)
    if args.figure:
        from figure import plot

        plot(d, *results, args.figure)
    print("PASS: benchmarks, both stars, 32 controls, seven TESS sectors, UV and supplementary NSS")
