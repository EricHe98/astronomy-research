"""Recompute contrasts, instrument checks, historical directions and infrared overlap."""

import hashlib
from itertools import product

import numpy as np
from numpy.testing import assert_allclose as close

from compare import (
    EPOCHS,
    agreement,
    directions,
    forecast,
    harmonic,
    higher,
    roll_control,
    roll_wave,
    scattering,
    stacks,
    transport,
    variants,
    vector_models,
)
from measure import by_roll, calibration, combine, load, metric, reduce
from motion import compare, gate
from stis import fit, two_minima, wrap
from webb import BANDS, profile


def sources():
    for name, expected in [
        (
            "stamps.npz",
            "0debdc7db273dd770dd52d8f033713174eb58ba9856ac123c747def1c6248eda",
        ),
        (
            "webb.npz",
            "2b947302f7b8674a6ccb0f861b5203f5d7946e90255011414712e3ad0aa7cbaa",
        ),
    ]:
        h = hashlib.sha256()
        with np.load(name) as z:
            for k in sorted(z.files):
                h.update(k.encode())
                h.update(z[k].tobytes())
        assert h.hexdigest() == expected, name
    data = load()
    assert len(data[0]) == len(data[1]) == 85
    assert all(
        a["target"]
        == (
            "V-TW-HYA"
            if a["role"] == "disk"
            else ("PSF-TW-HYA" if a["proposal"] == 13753 else "PSF-REF-HD85512")
        )
        for a in data[0]
    )
    jobs = {k: reduce(*data, k) for k in EPOCHS}
    assert [len(r) for r in jobs.values()] == [12, 12, 4, 2, 4, 4]
    for rows in jobs.values():
        n = len(rows) // (4 if len(rows) == 12 else 2)
        for i, row in enumerate(rows):
            assert abs(wrap(row["pa"] - rows[i % n]["pa"])) < 0.03
    return jobs


def reference_split(rows):
    # Repeat registration using only one comparison frame per stop.
    tests = []
    for i, j in product(range(2), range(3)):
        sub = []
        for m in rows:
            ref = m["stars"][j if m["bar"] else i]
            sub.append(dict(m, ref=ref, fit=fit(m["raw"], ref)))
        p = stacks(sub, 88)
        v = combine(p)
        tests.append(
            np.r_[metric(v)[:6], harmonic(v), [metric(x)[3] for x in by_roll(p)]]
        )
    return np.array(tests)


def discrimination(jobs, days):
    # Retrospective: target-only roll subtraction has no HD 85512 flux in the fit.
    v = jobs["mar24"]
    source = combine(stacks(jobs["mar16"], 88))
    for a, b, pa in [(v[0], v[1], [248.51, 234.22]), (v[2], v[3], [246.01, 244.88])]:
        waves = np.array(
            [
                roll_wave(l["raw"], r["raw"], l["pa"], r["pa"], a["bar"])
                for l, r in ((a, b), (b, a))
            ]
        )
        print(
            a["stop"],
            "Both roll orders, angle, amplitude, usable bins, RMS before/after",
            waves,
        )
        close(waves[:, 0], pa, atol=0.05)
        tests = roll_control(a, b, source)
        print(
            "Blank and 2016 insertions in both orientations, angles/amplitudes",
            tests[:, :, :2],
        )
        assert tests[0, :, 1].max() < 0.23 * waves[:, 1].min()
        assert abs(wrap(tests[1:, :, 0] - np.array([[245.0], [65.0]]))).max() < 33
    src = variants(jobs["jun"], 88)
    z = transport(src, days)
    assert z.shape == (1440, 8)
    out = metric(forecast(src[0], days))
    print(
        "2021 illumination rotated over fixed scattering, nominated gas geometry", out
    )
    close(out[2:4], [0.88327, -0.22495], atol=0.0001)
    for q in np.reshape(z, (5, -1, 8)):
        print(
            "inclination, near side, SW and D ranges",
            q[0, :2],
            q[:, 6:].min(0),
            q[:, 6:].max(0),
        )
    close(z[:, 6:].max(0), [1.02691, 0.05725], atol=0.0001)
    obs = np.array([metric(v) for v in variants(jobs["mar24"], 88)])
    assert np.min(obs[:, 2]) > 1.35 and np.min(obs[:, 3]) > 0.21


def radial(rows):
    from stis import profile as ring, residual, SCALE

    for rho, angle in [
        (68, 107.5),
        (80, 97.5),
        (85, 22.5),
        (88, 22.5),
        (95, 57.5),
        (110, 57.5),
        (141, 27.5),
    ]:
        data = metric(combine(stacks(rows, rho)))
        print("Optical N/E/SW, D, extrema", rho, data)
        close(data[4], angle)
    wide = combine(
        np.array(
            [
                ring(
                    residual(m["raw"], m["ref"], m["fit"], bar=m["bar"]),
                    m["fit"],
                    m["pa"],
                    88,
                    0.205 / SCALE,
                )
                for m in rows
            ]
        )
    )
    close(metric(wide)[[2, 4]], [1.412, 52.5], atol=0.002)


def main():
    np.set_printoptions(precision=4, suppress=True, linewidth=124)
    jobs = sources()
    from corners import check
    from webb import middle

    middle()
    check(combine(stacks(jobs["mar16"], 88)))
    radial(jobs["mar24"])
    for k in ["jun", "mar23", "mar24"]:
        rows = jobs[k]
        n, inj = calibration(rows, 88)
        print(k, "blank D min, max, number > |0.10|, recovery at 10/20/35%")
        print(n[:, 3].min(), n[:, 3].max(), sum(abs(n[:, 3]) > 0.10), inj)
        if k == "jun":
            assert np.array_equal(inj[:, 1:], [[30, 37], [69, 72], [72, 72]])
            assert abs(n[:, 3]).max() < 0.10
            for rho, expected in [(88, [42.5, 167.5]), (141, [22.5, 112.5])]:
                p = stacks(rows, rho)
                close(two_minima(combine(p)), expected)
                print(
                    "June low sectors",
                    rho,
                    expected,
                    "stops",
                    [two_minima(combine(a)) for a in np.split(p, 2)],
                )
        else:
            print(
                k, "individual reference pairs, sectors, D, low/high, harmonic, roll D"
            )
            split = reference_split(rows)
            print(split)
            if k == "mar24":
                assert split[:, 3].min() > 0.28 and abs(n[:, 3]).max() < 0.25
    stamps = np.array([np.mean([a["mjd"] for a in r]) for r in jobs.values()])
    print("STIS mean MJDs", stamps)
    discrimination(jobs, stamps[-1] - stamps[2])
    h = np.array([directions(v) for v in jobs.values()])
    print("88 au first harmonic, relative amplitude, stress extrema", h)
    close(h[:, 0], [223.16, 244.71, 291.03, 225.16, 280.47, 245.15], atol=0.05)
    print(
        "Fixed, rotating, fixed + rotating. RMS, last forecast PA, amplitude, absolute vector error"
    )
    print(
        vector_models(stamps, h),
        vector_models(np.delete(stamps, 3), np.delete(h, 3, axis=0)),
    )
    for g, i in product([0.3, 0.6, 0.9], [5, 8.74]):
        z = scattering(g, i)
        print("Fixed scattering", g, i, harmonic(z), metric(z)[:4])
    for rho in [88, 141]:
        print("Radius", rho, "au")
        ps = {k: stacks(rows, rho) for k, rows in jobs.items()}
        curves = {k: combine(p) for k, p in ps.items()}
        for k, v in curves.items():
            print(
                k,
                "bins, m=1, sectors, D, minimum, maximum, counts",
                sum(np.isfinite(v)),
                harmonic(v),
                metric(v),
            )
            print("roll directions", [round(harmonic(y)[0], 2) for y in by_roll(ps[k])])
        for k in ["mar23", "mar24"]:
            q, rolls, masks, stress, passed, floor = gate(jobs[k], rho)
            a, b = by_roll(ps[k])
            print(
                k,
                "rolls, stops, stress, gate, floor, roll RMS",
                rolls,
                masks,
                stress,
                passed,
                floor,
                np.sqrt(np.nanmean((a - b) ** 2)),
            )
            if rho == 88:
                assert passed.all() == (k == "mar24")
                if k == "mar24":
                    close(q[:6], [0.779, 0.767, 1.406, 0.308, 22.5, 237.5], atol=0.001)
                    assert q[3] > 0 and np.all(masks[:, 3] > 0)
                    allm = np.array([metric(x) for x in variants(jobs[k], 88)])
                    delta = allm[:, 2] - allm[:, 0]
                    print("SW minus north", delta[0], delta.min(), delta.max())
                    valid = np.isfinite(a + b + np.roll(b, -6))
                    print(
                        "Common bins, detector then sky RMS",
                        valid.sum(),
                        [
                            np.mean((a - np.roll(b, s))[valid] ** 2) ** 0.5
                            for s in [-6, 0]
                        ],
                    )
                    full = combine(stacks(jobs[k], 88, strict=True))
                    print("Valid bilinear support", metric(full), harmonic(full))
                    assert metric(full)[3] > 0.20
        shifts, _ = compare(ps["mar23"], ps["mar24"])
        print(
            "2023 -> 2024 support, RMS at 0/+22.9/-22.9, best angle, support, RMS",
            shifts,
        )
        if rho == 88:
            close(shifts[0, 1:5], [0.1916, 0.2277, 0.1439, -15], atol=0.001)
            old, new = curves["mar16"], curves["mar24"]
            pair = np.array([np.corrcoef(np.roll(old, k), new)[0, 1] for k in [0, 36]])
            print("2016 vs 2024 at 0 and 180 degrees", pair)
            close(pair, [0.926, -0.831], atol=0.001)
            print("After first harmonic removal", agreement(higher(old), higher(new)))
        for band in BANDS:
            w, ext = profile(band, rho)
            expected = {
                (88, "F200W"): [13.9, 245.9],
                (88, "F444W"): [6.1, 219.6],
                (141, "F200W"): [359.6, 242.6],
                (141, "F444W"): [349.9, 242.4],
            }
            close(ext, expected[rho, band], atol=0.06)
            print(band, "extrema, m=1 and sectors", ext, harmonic(w), metric(w))
            print(
                "zero rotation r, count at least this high, max r, best shift. Full then SW omitted"
            )
            for k, v in curves.items():
                print(k, agreement(v, w), agreement(v, w, True))
            if rho == 88:
                v = curves["mar24"]
                close(
                    agreement(v, w)[:2],
                    [0.823, 1] if band == "F200W" else [0.667, 8],
                    atol=0.001,
                )
                print("Removing first harmonic", agreement(higher(v), higher(w)))
    print(
        "PASS | TW Hya • 85 Hubble products, six epochs, three Webb bands, both radii"
    )


if __name__ == "__main__":
    main()
