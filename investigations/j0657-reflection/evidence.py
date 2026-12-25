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


def main():
    report = json.loads((Z / "pair.json").read_text())
    report["physics"] = physics(report)
    photo = run()
    report["light"] = photo
    plx = photo["source"]["parallax"]
    err = photo["source"]["parallax_error"]
    report["physics"]["distance_ly"] = [3261.56 / value for value in [plx + err, plx, plx - err]]
    report["physics"]["MG"] = photo["source"]["phot_g_mean_mag"] - 10 + 5 * np.log10(plx)
    report["prior"] = dict(
        VSX=1540452, period_d=0.1300346, type="R", neighbor_VSX=1703590, neighbor_period_d=5.4674359
    )
    assert photo["differential"]["amplitude"] > 0.05 and photo["differential"]["N"] > 700
    assert (
        np.max(
            np.abs(
                np.array(report["Ha"]["free_phase"]["equal"])
                - report["unsmeared"]["free_phase"]["equal"]
            )
        )
        < 0.02
    )
    report["notes"] = dict(
        time="barycentric MJD TDB",
        speed="km/s",
        positive="recession",
        phase_zero="faintest, BJD TDB 2459276.5 plus 0.335 circles",
        intervals=[0.025, 0.16, 0.5, 0.84, 0.975],
        models=["positive sine", "negative sine", "stationary", "no emission"],
        flux="1e-17 erg/s/cm^2/Angstrom",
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
    cycle = np.array([(r["t"] - 59276) * 1440 / PER - 0.335 for r in report["rows"]])
    assert np.array_equal(np.floor(cycle), [-22] * 2 + [-15] * 2 + [-7] * 4 + [131] * 3)
    ref = alias["reference"]
    assert abs(alias["fine"]["delta"]["logZ"] - ref["delta"]["logZ"]) < 0.05
    for name in ["reference", "sky", "loose", "Hbeta"]:
        v = alias[name]["delta"]
        assert v["logZ"] > 0 and v["two_strong"] < 0 and v["omit"]["59273"] < 0
        assert v["strong_locked"] > 0
        assert np.isclose(v["predict_omitted"]["59273"], v["logZ"] - v["omit"]["59273"])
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
            assert previous == prior, (
                "Catalogue or paper changed. Inspect before replacing the archived results."
            )
        for a, b in zip(old["rows"], report["rows"], strict=True):
            assert a["sha"] == b["sha"] and a["exp"] == b["exp"], "Spectrum changed"
        if old["light"]["hashes"] != photo["hashes"] or any(
            old["light"]["TESS"][k]["sha"] != photo["TESS"][k]["sha"]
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
