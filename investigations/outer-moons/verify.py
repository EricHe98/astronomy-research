"""No network or local cache. --audit prints the full sensitivity and control ledgers."""

import argparse

import numpy as np

from beam import map_test
from checks import summary
from motion import ORB, beta, estimate, group, load, refine, relative, setup, signal
from tests import injection


def check(x, ref, tol=5e-5):
    np.testing.assert_allclose(x, ref, rtol=0, atol=tol)


def physics(B):
    m = B * 267.5
    return [B / (1 - B), m, 4815 * B, m * 1e6 / (np.pi / 6 * 403**3)]


def run(audit):
    t = np.loadtxt("relative.csv", delimiter=",", skiprows=1)
    scans = np.genfromtxt(
        "scans.csv", delimiter=",", names=True, encoding="utf8", dtype=None
    )
    assert len(np.unique(scans["transit_id"])) == len(scans)
    assert (scans["n"] <= scans["ntotal"]).all() and (
        scans["nclean"] <= scans["n"]
    ).all()
    assert np.array_equal(scans["mp"][scans["n"] < 3], [120347])
    ref = {
        90482: (600, 69, 34, 44, 9),
        174567: (403, 47, 28, 33, 15),
        120347: (179, 24, 17, 16, 17),
    }
    results = {}
    for n, (nt, nd, ng, k, npos) in ref.items():
        a = load(n)
        all_rows = scans[scans["mp"] == n]
        assert all_rows["ntotal"].sum() == nt
        assert np.sum(t[:, 0] == n) == npos
        s = summary(n, t, True)
        results[n] = s
        assert s["scans"] == [nd, ng, k]
        d, x, _y = setup(a, n, s["phase"][0])
        assert np.linalg.matrix_rank(d) == 6
        check(
            estimate(d, x, signal(x, 0.07, beta(n), 55) + d @ np.arange(6), beta(n))[0],
            0.07,
            1e-9,
        )
        assert group(a["jd"])[-1] + 1 == ng
        if n == 90482:
            v = t[t[:, 0] == -n]
            z = relative(v[:, 1], v[:, 2:5], ORB[n], s["phase"][0])
            assert np.all(np.sign(z) == np.sign(v[:, 5:7]))
            if audit:
                print(
                    "ALMA external positions and predictions",
                    np.c_[v[:, 5:7], z].round(2),
                )
        else:
            obs = map_test(n, t)
            if audit:
                for key, val in obs.items():
                    if key != "image":
                        print(n, key, np.round(val, 4))
            if n == 174567:
                check(obs["shift"], [-93.37, 98.03], 0.03)
                check(obs["expected"][0], [-98.36, 100.05], 0.02)
                check(
                    [obs["delta"][0], obs["peak_snr"], obs["outer_max"]],
                    [5.38, 8.31, 3.19],
                    0.03,
                )
            else:
                check(obs["forced"], [0.0767, 0.059], 0.0005)
        print(
            n,
            "B, RMS, null RMS, gains over null and light-only, normalized gain",
            np.round(s["fixed"], 5),
            "phase exceedances",
            s["scramble"][0],
        )
        if audit:
            e = t[t[:, 0] == n]
            yrs = (e[:, 1] - 2451544.5) // 365.25
            ph = [refine(e[yrs != yr], n)[0] for yr in np.unique(yrs)]
            print("External orbit phase delete-year range", min(ph), max(ph))
            for label, v in s.items():
                print(label, np.round(v, 6))
            if len(all_rows) != nd:
                A, z, w = setup(all_rows, n, s["phase"][0])
                print("With short transit", estimate(A, z, w, beta(n))[:2])
    o, v, a = [results[n] for n in ref]
    check(o["phase"], [10.1029, 12.65], 0.01)
    check(o["profiled"], [54, 0.13325, 1.04989], 0.0001)
    check(o["fixed"][:2], [0.13336, 1.05046])
    check(o["accepted"][:2], [28, 0.11164])
    check(o["reserve"][-1], 1.00770)
    check(
        v["pred"],
        [
            0.1707,
            2.5202,
            -2.6103,
            -1.0114,
            0.7921,
            1.9032,
            1.8674,
            0.7418,
            3.2824,
            2.2871,
            -1.9282,
            -1.4872,
            -0.8464,
            2.326,
        ],
        0.00006,
    )
    check(
        a["pred"],
        [0.1376, -0.137, 0, -0.0102, 0.0118, 0.0996, -0.0945, 0.0012],
        0.00006,
    )
    check(v["reserve"], [0.05398, 1.98966, 26.40935, 7.11088, 0.76114])
    check(a["reserve"][0], 0.01526)
    check(a["reserve"][3], 0.23834)
    check(v["fixed"], [0.046706, 2.74168, 3.76293, 312.21086, 719.08844, 22.04939])
    check(v["holl"], [0.11520, 2.69042])
    check(v["bound0"][:2], [0.01782, 0.00970])
    check(v["mag_gap"], [0.203342, 0.018515, 0.024561])
    check(v["outer"][0][2], 0.03529)
    check(v["outer"][1][2], 0.00718)
    check(v["dropyear"], [0.04392, 0.05165, 0.00525])
    check(v["mass_range"], [[0.02726, 0.08562], [0.029, 0.1062], [0.029, 0.06344]])
    check(v["gmag"][1:4], [0.26292, 0.03492, 0.04863])
    check(v["rivals"][-1], [0.16, 133, 2.74072, 8.11681])
    check(a["fixed"][:2], [0.0175, 2.62138])
    assert v["fixed"][-1] > 7 > a["fixed"][-1]
    assert [results[n]["scramble"][0] for n in ref] == [0, 0, 981]
    if audit:
        for f in [v["fixed"][0], v["holl"][0], 0.11 / 1.11, 0.16 / 1.16]:
            print(
                "q, mass (1e18 kg), radius (km), density (g/cm3)",
                np.round(physics(f), 5),
            )
        injection()
    from occultation import analyse, norm

    vec, v, yrs, _plane, shape, cases, rms, pds, ledger, err = analyse(audit)
    check(vec, [-67.00, 123.33], 0.01)
    check(v, [0.07068, 0.07278, -4.172, 9.022, -0.641], 0.002)
    check(v[0], 0.07068, 0.0001)
    check([min(yrs[:, 0]), max(yrs[:, 0]), err], [0.0590, 0.0925, 0.02783], 0.0002)
    check(norm(vec) * v[0], 9.92, 0.02)
    check(shape[:4], [3.64, -0.35, 383.31, 0.0703], 0.02)
    check(cases[:, 3], [3.048, -5.670, -3.661, -8.731], 0.005)
    check(rms, [1.2685, 1.3154], 0.001)
    check(pds[0], 0.07275, 0.0002)
    assert (
        len(ledger) == 10
        and len({row[1] for row in ledger if row[2] == "primary"}) == 5
    )
    check(
        [row[3][0, 2] for row in ledger if row[2] == "primary"],
        [2.332, 1.107, 0.890, 0.930, 2.021, 2.167],
        0.003,
    )
    check(physics(v[0]), [0.07605, 18.906, 340.31, 0.55168], 0.04)
    print(
        "PASS · Two moons, independent images and shadow, signed scans, five additional comparison bodies."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--audit", action="store_true")
    run(p.parse_args().audit)
