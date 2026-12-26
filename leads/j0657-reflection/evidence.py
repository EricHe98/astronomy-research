"""Rebuild the compact evidence record and run numerical guard checks."""

import json
from pathlib import Path

import numpy as np
from archive65 import PER, Z
from photometry import run


def physics(dat):
    # All masses in solar units. Emission location is a scenario, not a correction inferred from data.
    def mass(k):
        return PER * 60 * k**3 / (2 * np.pi * 1.3271244e11)

    kem = dat["Ha"]["tests"]["all_35"]["K"][2]
    cases = []
    for kwd in [80.0, 100.0, 130.0]:
        for factor in [1.0, 0.85, 0.70]:
            k2 = kem / factor
            cases.append(
                dict(
                    K1=kwd,
                    fraction=factor,
                    K2=k2,
                    q=kwd / k2,
                    a_sini_km=(kwd + k2) * PER * 60 / (2 * np.pi),
                    m1_sin3=mass(k2 + kwd) * k2 / (k2 + kwd),
                    m2_sin3=mass(k2 + kwd) * kwd / (k2 + kwd),
                )
            )
    return dict(
        spin_radius_min=kem * PER * 60 / (2 * np.pi * 695700),
        uncorrected_function=mass(kem),
        scenarios=cases,
        doubled_mass_function={
            name: [2 * mass(k) for k in dat[name]["free_phase"]["2"]["K"]]
            for name in ["Ha", "unsmeared"]
        },
        alias_assumption="The emission follows the companion center of mass in a circular orbit, with P = 2 times the brightness period.",
    )


def heating(photo):
    """Scale test only. No extinction, reflection, atmosphere or fitted radii."""
    from scipy.constants import Stefan_Boltzmann as sigma
    from scipy.constants import c, h, k, parsec

    r = photo["ZTF"]["411204100011640"]
    d = parsec * 1000 / photo["source"]["parallax"]
    lo, hi = c / 700e-9, c / 560e-9
    nu = np.linspace(lo, hi, 501)
    # AB top-hat approximation and isotropic-equivalent peak-to-trough luminosity.
    fnu = 3631e-26 * 10 ** (-0.4 * r["mean_mag"])
    change = 4 * np.pi * d**2 * fnu * (hi - lo) * 2 * np.sinh(0.4 * np.log(10) * r["amplitude"])
    sun, lsun = 6.957e8, 3.828e26
    r2, a, t2 = 0.20, 0.90, 3100.0

    def rflux(t):
        return np.trapezoid(2 * np.pi * h * nu**3 / c**2 / np.expm1(h * nu / (k * t)), nu)

    scenarios = []
    for r1 in (0.013, 0.025, 0.04):
        for t1 in (10160.0, 15000.0, 20000.0, 25000.0):
            wd = 4 * np.pi * (r1 * sun) ** 2 * sigma * t1**4
            intercepted = wd * (r2 / (2 * a)) ** 2
            day = (t2**4 + intercepted / (2 * np.pi * (r2 * sun) ** 2 * sigma)) ** 0.25
            excess = 4 * np.pi * (r2 * sun) ** 2 * (rflux(day) - rflux(t2))
            scenarios.append(
                dict(
                    R1=r1,
                    T1=t1,
                    wd_Lsun=wd / lsun,
                    intercept_Lsun=intercepted / lsun,
                    max_lambert_to_required=4 * intercepted / change,
                    day_K=day,
                    thermal_to_required=excess / change,
                    primary_r_over_mean=(r1 * sun / d) ** 2 * rflux(t1) / (fnu * (hi - lo)),
                )
            )
    return dict(R2=r2, T2=t2, a=a, delta_r_Lsun=change / lsun, scenarios=scenarios)


def main():
    report = json.loads((Z / "pair.json").read_text())
    report["physics"] = physics(report)
    photo = run()
    report["light"] = photo
    report["physics"]["heating"] = heating(photo)
    plx = photo["source"]["parallax"]
    err = photo["source"]["parallax_error"]
    report["physics"]["distance_ly"] = [3261.56 / value for value in [plx + err, plx, plx - err]]
    report["physics"]["MG"] = photo["source"]["phot_g_mean_mag"] - 10 + 5 * np.log10(plx)
    report["prior"] = dict(
        VSX=1540452, period_d=0.1300346, type="R", neighbor_VSX=1703590, neighbor_period_d=5.4674359
    )
    assert photo["differential"]["amplitude"] > 0.05 and photo["differential"]["N"] > 700
    for model in ("Ha", "unsmeared"):
        free = report[model]["free_phase"]
        assert set(free["sensitivity"]) == {
            "gamma300",
            *[f"drop{r['day']}" for r in report["rows"]],
        }
        for fit in [free, *free["sensitivity"].values()]:
            assert np.isclose(sum(fit["equal"]), 1) and np.isclose(sum(fit["skeptical"]), 1)
    (core,) = [r["Ha_core"] for r in report["rows"] if r["exp"] == 326388]
    pixels = [p for p in core if 110 < p["v"] < 350]
    assert [p["combine_rejected"] for p in pixels] == [False, True, True, False]
    assert np.allclose(
        [p["flux"] for p in pixels], np.linspace(pixels[0]["flux"], pixels[-1]["flux"], 4)
    )
    assert all(p["ivar"] == 0 for p in pixels[1:3])
    assert (
        max(
            np.ptp([r["oi"] for r in report["rows"] if r["day"] == day])
            for day in {r["day"] for r in report["rows"]}
        )
        < 4
    )
    report["notes"] = dict(
        time="barycentric MJD TDB",
        speed="km/s",
        positive="recession",
        phase_zero="faintest, BJD TDB 2459276.5 plus 0.335 cycles",
        intervals=[0.025, 0.16, 0.5, 0.84, 0.975],
        models=["positive sine", "negative sine", "stationary", "no emission"],
        flux="1e-17 erg/s/cm^2/Angstrom",
        Ha_integral="1e-17 erg/s/cm^2, conditional on 90 km/s width",
        tess="electron/s",
        photometry="mag",
    )
    assert len(report["rows"]) == 11
    assert report["Ha"]["tests"]["reorder"]["trials"] == 576
    for cut in ["all", "clean", "59275", "59293"]:
        assert report["Ha"]["tests"][cut + "_35"]["K"][0] > 0
    for e in ("sky", "stress", "linear", "Hb", "unsmeared"):
        assert report[e]["tests"]["all_35"]["K"][0] > 0
    assert (
        abs(report["fine"]["tests"]["all_35"]["K"][2] - report["Ha"]["tests"]["all_35"]["K"][2]) < 1
    )
    assert all(photo["TESS"][str(s)]["amplitude"] > 0 for s in [33, 87, 111])
    assert len(photo["ZTF"]) == 10
    assert all(
        report["absorption"][c]["fits"]["1_locked_35"]["b"][1] > 0 for c in report["absorption"]
    )
    # For line model variants the pixels are the same. Keep them once only.
    for name in ["fine", "stress", "linear", "sky", "unsmeared"]:
        report[name].pop("points")

    # Retrospective tests. Require the entire grid, not a partially completed run.
    def read_check(name):
        return json.loads((Z / (name + ".json")).read_text(encoding="utf8"))

    alias, odd, prior = map(read_check, ["alias26", "odd26", "bibliography"])
    assert set(alias) == {"reference", "fine", "sky", "loose", "gamma400", "gamma600", "Hbeta"}
    assert report["gaussian_truncate_sigma"] == 8
    assert all(
        r["gaussian_truncate_sigma"] == report["gaussian_truncate_sigma"] for r in alias.values()
    )
    cycle = np.array([(r["t"] - 59276) * 1440 / PER - 0.335 for r in report["rows"]])
    assert np.array_equal(np.floor(cycle), [-22] * 2 + [-15] * 2 + [-7] * 4 + [131] * 3)
    ref = alias["reference"]
    assert abs(alias["fine"]["delta"]["logZ"] - ref["delta"]["logZ"]) < 0.05
    for name in ["reference", "sky", "loose", "Hbeta"]:
        v = alias[name]["delta"]
        assert v["logZ"] > 0 and all(
            np.isfinite(v[k]) for k in ("two_strong", "minus388", "minus388_no_first")
        )
        assert v["strong_locked"] > 0
        for night, omitted in v["omit"].items():
            assert np.isclose(v["predict_omitted"][night], v["logZ"] - omitted)
        for branch in ("short", "long"):
            y = alias[name][branch]["new_night"]
            assert len(y) == 24 and np.allclose([p["cycle"] for p in y[:2]], cycle[:2])
            assert all(np.all(np.diff(r["v"]) >= 0) for r in y)
    assert [odd[k]["N"] for k in ("Gaia", "r", "TESS")] == [76, 742, 17199]
    vac = prior["catalogs"]["DA_DWD_DR19-1.0.1.fits"]
    assert [(s["matches"], s["J0831"]) for s in vac] == [(0, 1), (0, 5)]
    assert sorted(q["mjd"] for q in prior["catalogs"]["SnowWhite19.fits.gz"][0]["values"]) == [
        59273,
        59274,
        59275,
        59293,
    ]
    report["scrutiny"] = dict(
        baseline="516b041",
        retrospective=True,
        cycles=cycle.tolist(),
        alias=alias,
        alternate=odd,
        priority=prior,
    )
    file = Path(__file__).with_name("evidence.json")
    if file.exists():
        old = json.loads(file.read_text(encoding="utf8"))
        if "scrutiny" in old:
            previous = old["scrutiny"]["priority"]
            assert all(previous[key] == prior[key] for key in previous), (
                "Catalogue or paper changed. Inspect before replacing the archived results."
            )
        for a, b in zip(old["rows"], report["rows"], strict=True):
            assert a["sha"] == b["sha"] and a["exp"] == b["exp"], "Spectrum changed"
        if old["light"]["hashes"] != photo["hashes"] or any(
            old["light"]["TESS"][k].get("science_sha256", old["light"]["TESS"][k]["sha"])
            != photo["TESS"][k][
                "science_sha256" if "science_sha256" in old["light"]["TESS"][k] else "sha"
            ]
            for k in ["6", "7", "33", "87", "111"]
        ):
            raise ValueError(
                "Light input hashes changed. Inspect updates and preserve original evidence before rerunning."
            )
    file.write_text(
        json.dumps(report, indent=2, allow_nan=False, default=lambda z: z.item()) + "\n",
        encoding="utf8",
        newline="\n",
    )
    print("J0657 replay and sensitivity checks passed")


if __name__ == "__main__":
    main()
