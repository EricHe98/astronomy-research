"""Offline replay. No network, hidden cache, or file writes."""

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np

import control as c
import modes as mo
from obtain import EARLY, LATE


def series(m):
    return ([m[f"S{s}"] for s in EARLY], [m[f"S{s}"] for s in LATE])


def assert_near(actual, expected, tol=0.0006):
    np.testing.assert_allclose(actual, expected, atol=tol, rtol=0)


def primary(m, early, late):
    with open("visits.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 12
    for row in rows:
        assert int(row["bins"]) == m[row["visit"]].shape[1]
        assert len(bytes.fromhex(row["science_sha256"])) == 32
    assert [
        sum(int(row[col]) for row in rows[4:]) for col in ["raw", "used", "bins"]
    ] == [52068, 51348, 9294]
    amp = mo.benchmark(m)
    print("KIC 8164262, strongest n and amplitude", amp.argmax() + 4, amp.max())
    assert amp.argmax() + 4 == 229 and 0.7 < amp.max() < 1.3
    e = np.stack([mo.eclipse(*a[:2]) for a in early + late])
    dt = (e[:, 0] - mo.T + mo.P / 2) % mo.P - mo.P / 2
    print("Eclipse time, depth, width, O-C in min", np.c_[e[:, :3], dt * 1440])
    assert_near((e[:4, 0] - mo.DATES) * 1440, [7.74, -32.54, 3.14, -6.98], 0.05)
    assert np.all((e[:, 1] > 30) & (e[:, 1] < 70))
    print(
        "n, train amp/phase, later amp/phase, scale, gain vs zero, printed gain, positive signs, standardized projection, single/family counts, grouped single/family"
    )
    f = mo.forecasts(early, late)
    print(f)
    passed = np.where(mo.N == 7, f[:, 10] <= 0.01 * 32768, f[:, 11] <= 0.05 * 32768)
    passed &= (f[:, 6] > np.maximum(f[:, 7], 0)) & (f[:, 8] >= 3)
    assert mo.N[passed].tolist() == [27]
    np.testing.assert_array_equal(f[:, 10:], [
        [27526, 32768, 27703, 32768], [4852, 26218, 8453, 30232],
        [23341, 32768, 23311, 32768], [5708, 28079, 6634, 29690],
        [32302, 32768, 31320, 32768], [507, 4492, 996, 7275],
        [171, 3806, 59, 3130], [120, 557, 169, 430],
        [14246, 32665, 14575, 32682], [17398, 32742, 17286, 32743],
    ])
    assert_near(f[7, 1:8], [1.608, -0.205, 1.279, -0.145, 0.738, 0.621, 0.016])
    assert_near(f[9, [1, 3, 6]], [1.573, 0.056, -1.307])
    w = mo.train(early)
    b = mo.stack(late)[1]
    print("compound", mo.compound(w, b), mo.compound(w, b, (0, 0, 1, 2)))
    for freq in [mo.N / mo.P, mo.FREE]:
        g, b = mo.stack(late, f=freq)
        print(
            "n=27 or printed rival, four gains",
            mo.gain(g[:, 7], b[:, 7], mo.train(early, f=freq)[7]),
        )
    for opt in [{"ap": 2}, {"sky": 3}, {"mask": 0}, {"mask": 0.1}, {"ap": 3}]:
        print(opt, mo.forecasts(early, late, **opt)[7])
    return w


def independent(m, w):
    rows, bad, filtered = c.neighbors(m, w)
    print(
        "Neighbors in catalog order. Separation, G, RP, original and cleaned signed G, yearly error, RP-scaled signal",
        rows,
    )
    print("bad epochs from other stars", bad)
    assert (rows[1:, 3:5] > 0).sum(0).tolist() == [25, 13]
    print(
        "band, n, amp/phase, signed ppt, annual and weekly errors, weekly exceedances"
    )
    for key in ["g", "V", "G", "BP", "RP", "field_V"]:
        a = m[key]
        u, _ = c.independent(a, w)
        print(key, len(c.observations(a)[0]), u[7], "all signed", u[:, 2])
        if key in ["g", "G"]:
            assert np.argmax(u[:, 2]) == 7
    for a in [filtered["G"], m["G"][:, m["G"][0] < m["S9"][0, 0]]]:
        print("field cut or pre-TESS G", c.independent(a, w)[0][7])
    assert_near(rows[0, 3:5], [3.037, 2.609])
    for source, annual, weekly in [(m, 113, 60), (filtered, 53, 117)]:
        for length, count in [(None, annual), (7, weekly)]:
            cmp, groups, draws = c.common_null(source, w, length)
            print("joint, block, groups, draws", length, groups, draws, cmp[7])
            assert cmp[7, -1] == count and np.argmax(cmp[:, 1]) == 7
    with_v = c.common_null(dict(filtered, V=m["V"]), w, None, ("g", "G", "V"))
    print("retrospective g, clean G and V, annual flips", with_v[0][7], with_v[2])
    assert with_v[0][7, -1] == 340 and with_v[2] == 16384
    for key in ["g", "V"]:
        for phase in [0, 0.03, 0.33]:
            print(key, phase, c.ground_feature(m[key], phase))


def challenges(m, early, late, w):
    # Retrospective. All variants share the original streams.
    _, _, filtered = c.neighbors(m, w)
    outside = dict(filtered, V=m["V"])
    comparisons = [c.fixed_rivals(early, outside[k]) for k in ("G", "g", "V")]
    print("Fixed rivals in cleaned G, g, V. f, gain, exact advantage, year SE, minimum advantage")
    print(np.array(comparisons))
    assert_near(np.array(comparisons)[:, 1, 2:4],
                [[3.643, 2.470], [3.820, 1.861], [1.662, 1.930]], .002)
    assert all(np.all(r[1:, 4] > 0) for r in comparisons[:2])
    assert comparisons[2][4, 2] < 0  # V favors the daily mirror
    for fraction in (.25, 1/3):
        a = c.excise_arc(late, outside, w, fraction)
        print("Arc removed, minimum projected ppt, nonpositive counts",
              fraction, a.min(0), (a <= 0).sum(0))
        if fraction == .25:
            assert_near(a.min(0), [.203, .623, .535, .786, 1.140, 1.063, -.198], .001)
        else:
            assert (a <= 0).sum(0).tolist() == [1, 0, 0, 0, 0, 0, 19]

    shifted = []
    for a in early + late:
        b = a.copy()
        mid = mo.eclipse(*a[:2])[0]
        b[0] -= (mid - mo.T + mo.P/2) % mo.P - mo.P/2
        shifted.append(b)
    print("Each sector tied to its own eclipse", c.stability(shifted))
    assert_near(c.stability(shifted), [1.407, -.182, .177, .025], .001)


def audit(m, early, late, w):
    allsets = early + late
    print("Injections by n. Zero, exact 1/2/4, printed 1/2/4, transient only")
    power = mo.completeness(early, late)[:, 3].reshape(10, 7)
    trans = mo.completeness(early, late, transients=True)[:, 3]
    print(np.c_[mo.N, power, trans])
    assert power[7].tolist() == [0, 51, 222, 256, 21, 18, 0] and trans[7] == 1
    print("Orbit segments", c.segments(allsets, w))
    print(
        "Bright aperture and sky at 27",
        [mo.polar(mo.train(allsets, ap=k)[7]) for k in [3, 4]],
    )
    print("Drop S99", mo.score(w, *mo.stack(late[:-1]))[1][7])
    print(
        "Fourier phase relative to periastron",
        0.25 - c.stability(allsets)[1] + 27 * 0.155 / mo.P,
        "simple l=2 phases",
        (0.25 + np.array([-2, 0, 2]) * (0.25 - 286.8 / 360)) % 0.5,
    )
    print(
        "g excluding Sky Patrol live layer",
        c.independent(m["g"][:, m["g"][0] < 4364], w)[0][7],
    )
    print("RP limited to 3 MAD scales", c.independent(m["RP"], w, clip=True)[0][7])
    c.other_features(allsets, m)
    print("Eclipse timing fits", c.timing(allsets))
    print("harmonic power, rotation and critical velocities", c.physical())
    for opts in [
        {},
        {"ap": 2},
        {"mask": 0.1},
        {"mask": 0.2},
        {"kind": "others"},
        {"kind": "wind"},
        {"hours": 24},
        {"hours": 9},
    ]:
        print(
            opts,
            c.stability(allsets, **opts),
            c.local_clock(allsets, opts)
            if not ("hours" in opts or opts.get("mask") == 0.2)
            else "",
        )
    _, _, cleaned = c.neighbors(m, w)
    outside = dict(cleaned, V=m["V"])
    print("Free-phase power. Frequency, TESS, cleaned G, g, V", c.alternatives(allsets, outside))
    assert_near(c.outlook(allsets), [[2461562.56993, .697], [2461562.61929, 1.436], [2461562.10776, .222]])
    c.scan(allsets, outside)


def main(full):
    np.set_printoptions(precision=7, linewidth=175, suppress=True)
    path = Path("light.npz")
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "97a73b18190c11fdfa41ec44bbf50184bfa29e9d5aae8864f271fe2dd51fe9db"
    )
    with np.load(path, allow_pickle=False) as m:
        early, late = series(m)
        w = primary(m, early, late)
        independent(m, w)
        challenges(m, early, late, w)
        a = early + late
        assert_near(c.stability(a), [1.418, -0.179, 0.170, 0.025])
        assert_near(
            c.local_clock(a), [0.8522898, 0.00004318, 31.67937, 0.001605], 0.00001
        )
        loc = c.deblend(m)
        print("Sector, Gaussian width, eclipse and signed amplitudes (WR, neighbor)", loc)
        assert np.all(loc[:, 4] > 0) and np.all(loc[12:, 5] < 0)
        assert_near(loc[12::3, 4], [2.70, 2.48, 3.49, 4.02], .006)
        f = np.linspace(1/6, 1/5.4, 3000)
        g, b = c.profile(a, f, ap=3)
        period = 1/f[mo.dot(b.mean(0), mo.solve(g.mean(0), b.mean(0))).argmax()]
        print("Strongest nearby period in bright aperture", period)
        assert_near(period, 5.70232, .0001)
        # The fifth harmonic of the bright aperture lies near ASAS-SN g's
        # strongest peak. Check it separately from the annual alias.
        freq = [27/mo.P, 5/period, .87894]
        gram, rhs = c.profile(a, freq)
        gain = mo.dot(rhs.mean(0), mo.solve(gram.mean(0), rhs.mean(0)))
        print("target power: 27/P, bright aperture fifth harmonic, g peak", gain)
        assert_near(gain, [1.01324, .17282, .06781])
        maps = np.array([c.imagecheck(m[f"D{s}"]) for s in EARLY + LATE])
        print("local map correlation, ratio, coincident peak", maps)
        assert np.all(maps[:, 1] > 0) and maps[:, 2].sum() == 3
        print(
            "sector amplitudes and phases n=27 and 54",
            np.array([mo.polar(mo.train([v])[[7, 9]]) for v in a]),
        )
        if full:
            audit(m, early, late, w)
    print(
        "PASS · primary n=7 failed, n=27 alone passed the family screen, independent phase checks reproduced."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--audit", action="store_true")
    main(p.parse_args().audit)
