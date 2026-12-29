"""Offline replay. Signed displacements in arcseconds on the tangent plane."""

import argparse
import csv

import numpy as np

import broad
from calibrate import calibration, field
from motion import basis, fit_all, gradient_test, correlate
from native import direct, ids, mask_injections, native
from register import AXIS, CROSS, LABEL, POS, XY, DX

BANDS = ("212", "470")
PRIOR = [None, None, None, 79, 81, 77, 83, 115, 34, 82, 83]
VARIANTS = [
    "small",
    "large",
    "smooth70",
    "smooth18",
    "bg450",
    "no_bg",
    "ahead",
    "behind",
    "left",
    "right",
]


def flags(t, i):
    e, n, c, margin, _scale, cover = t
    fail = []
    if not np.isfinite(t).all() or cover < 0.9:
        fail.append("coverage")
    if c < 0.65:
        fail.append("weak")
    if margin < 0.05:
        fail.append("ambiguous")
    if max(abs(e), abs(n)) >= 0.34:
        fail.append("edge")
    if 3 <= i <= 6 and not (0.07 < np.dot([e, n], AXIS) < 0.20):
        fail.append("benchmark_miss")
    return "+".join(fail) or "pass"


def rms(x):
    return np.sqrt(np.mean(np.square(x)))


def measure(data, b):
    images = data["images" + b]
    ties = data["ties" + b]
    fit = np.array([fit_all(k, b, i) for i, k in enumerate(images)])
    diff = fit[7, :, :2] - fit[8, :, :2]
    sep = XY[8] - XY[7]
    closure = diff @ AXIS
    radial = np.linalg.norm(sep) - np.linalg.norm(sep - diff, axis=1)
    floor, broad, tight, keep = field(ties)
    halves = np.sqrt(
        sum(rms((fit[i, 7:, :2] - fit[i, 0, :2]) @ AXIS) ** 2 for i in (7, 8))
    )
    variants = rms(closure[1:7] - closure[0])
    # Audit asserts the simulated errors are below the registration floor.
    err = max(floor, halves, variants)
    scale = 4.74047 * 321 * 365.25 / np.diff(data["mjd" + b]).item()
    return fit, closure, radial, err, scale, (broad, tight, keep, halves, variants)


def shape_range(pairs, band):
    """Cross aperture, smoothing and background choices. Keep even weak matches."""
    from itertools import product

    shifts = []
    for r, s, t in product(
        [0.6, 0.975, 1.3, 1.625, 1.8], [0.015, 0.038, 0.09], [0.12, 0.26, None]
    ):
        a, b = [correlate(pair, DX[band], r, s, t)[:2] for pair in pairs]
        shifts.append((a - b) @ AXIS)
    assert len(shifts) == 45 and np.isfinite(shifts).all()
    return min(shifts), max(shifts)


def rows(data):
    yield [
        "filter",
        "site",
        "ra_deg",
        "dec_deg",
        "prior_km_s",
        "status",
        "east",
        "north",
        "corr",
        "peak_gap",
        "rms_MJy_sr",
        "coverage",
        "outward",
        "cross",
        *VARIANTS,
    ]
    for b in (*BANDS, "444", "210", "466", "162"):
        if b == "444":
            start = 7
            fit, _, _ = broad.inspect(data["broad"])
        elif b == "162":
            start = 7
            fit = np.stack([fit_all(pair, "212", 7) for pair in data["intermediate"]])
            assert all(flags(t[0], 7) == "pass" for t in fit)
            shift = (fit[0, :, :2] - fit[1, :, :2]) @ AXIS
            dates = data["intermediate_dates"]
            local = data["local_dates"] - dates[0, 1]
            print("Local F162M detector baselines", local)
            assert np.all((732.50 < local) & (local < 732.53))
            print(
                "F162M earliest / mosaic mean / latest days",
                dates[1] - dates[0, ::-1],
                "axial shift",
                shift,
            )
            np.testing.assert_allclose(
                [shift[0], shift.min(), shift.max()],
                [0.097372, 0.089306, 0.109218],
                atol=0.00001,
            )
            assert (
                732 < dates[1, 0] - dates[0, 2] < 733
                and 746 < dates[1, 1] - dates[0, 1] < 747
            )
        elif b in ("210", "466"):
            ref = {"210": "212", "466": "470"}[b]
            start = 7
            fit = np.array(
                [
                    fit_all(z, ref, i)
                    for i, z in enumerate(data["neighbor" + ref], start)
                ]
            )
            diff = (fit[0, :, :2] - fit[1, :, :2]) @ AXIS
            dt = np.diff(data["neighbor_dates" + ref].mean(axis=1)).item()
            print(
                b,
                "days",
                dt,
                "closure (nominal, range)",
                diff[0],
                diff.min(),
                diff.max(),
            )
            assert (
                879 < dt < 880
                and np.all(diff > 0)
                and all(flags(t[0], i) == "pass" for i, t in enumerate(fit, start))
            )
            np.testing.assert_allclose(
                diff[0], 0.1127 if b == "210" else 0.1068, atol=0.0001
            )
        else:
            start = 0
            fit, *_ = measure(data, b)
        for i, t in enumerate(fit, start):
            proj = t[:, :2] @ basis(i).T
            nums = np.r_[t[0], proj[0], proj[1:, 0]]
            yield [
                b,
                LABEL[i],
                *POS[i],
                PRIOR[i] or "",
                flags(t[0], i),
                *[f"{x:.6f}" for x in nums],
            ]


def check_csv(data, write):
    truth = list(rows(data))
    # F470N minus F212N, holding the adjacent BS2 and BS1 out of the primary fit.
    axial = {
        (row[0], row[1]): float(row[truth[0].index("outward")]) for row in truth[1:]
    }
    offset = np.array(
        [axial["470", s] - axial["212", s] for s in ("BS4", "BS3", "BS2", "BS1")]
    )
    residual = offset[:2] - offset[2:].mean()
    print(
        "F470N - F212N along the jet in mas, BS4 through BS1",
        np.round(offset * 1000, 2),
        "minus BS2/BS1 mean",
        residual * 1000,
    )
    np.testing.assert_allclose(residual, [-0.00459, -0.01453], atol=0.00002)
    if write:
        with open("motions.csv", "w", newline="", encoding="utf8") as f:
            csv.writer(f, lineterminator="\n").writerows(truth)
    with open("motions.csv", encoding="utf8") as f:
        actual = list(csv.reader(f))
    assert actual[0] == truth[0] and len(actual) == len(truth) == 31
    for a, t in zip(actual[1:], truth[1:]):
        assert a[:6] == list(map(str, t[:6]))
        np.testing.assert_allclose(
            np.array(a[6:], float), np.array(t[6:], float), rtol=0, atol=3e-6
        )


def audit(images, b, observed, err):
    for sites in [(3, 4, 5, 6), (7, 8)]:
        z = calibration(images, b, sites=sites)
        null, signal = np.split(z[:, -1], 2)
        print(
            "injections",
            sites,
            "mean/sd/RMS error",
            [
                (round(t.mean(), 5), round(t.std(), 5), round(rms(t - g), 5))
                for t, g in [(null, 0), (signal, 0.128)]
            ],
            "null exceed",
            sum(null >= observed),
            "signal within floor",
            sum(abs(signal - 0.128) < err),
        )
        assert np.all(abs(signal - 0.128) < err)
        assert max(rms(null), rms(signal - 0.128)) < err
        assert not np.any(null >= observed)


def inspect(data, b, full):
    fit, closure, radial, err, scale, controls = measure(data, b)
    wide, tight, keep, halves, variants = controls
    assert sum(flags(fit[i, 0], i) == "pass" for i in range(3, 7)) == 3
    assert flags(fit[6, 0], 6) == "benchmark_miss"
    assert [i for i in range(3) if flags(fit[i, 0], i) != "pass"] == (
        [0, 1, 2] if b == "212" else [1]
    )
    assert [len(keep), sum(keep), len(wide), len(tight)] == (
        [13, 5, 12, 5] if b == "212" else [43, 14, 84, 8]
    )
    assert sum(abs(wide) >= closure[0]) == (2 if b == "212" else 0)
    assert not np.any(abs(tight) >= closure[0])
    assert 0.07 < np.median(fit[3:7, 0, :2] @ AXIS) < 0.2
    assert all(flags(fit[i, 0], i) == "pass" for i in (7, 8))
    assert np.all(closure > 0)
    print(
        "F" + b + "N axial",
        closure.round(5),
        "radial",
        radial[0],
        "transverse",
        (fit[7, 0, :2] - fit[8, 0, :2]) @ CROSS,
    )
    print(
        "control pairs N/RMS/abs exceed",
        [(len(a), rms(a), sum(abs(a) >= closure[0])) for a in (wide, tight)],
        "ties",
        len(keep),
        sum(keep),
    )
    print(
        "halves/variants",
        halves,
        variants,
        "km/s",
        scale * np.array([closure[0], err, radial[0]]),
    )
    expected = {
        "212": [0.1028, 0.0974, 0.020, 0.06826],
        "470": [0.1127, 0.1100, 0.03107, 0.03779],
    }[b]
    np.testing.assert_allclose(
        [closure[0], radial[0], err, rms(wide)], expected, atol=0.0001
    )
    assert closure[0] > (3 if b == "212" else 2) * err
    separation = XY[8] - XY[7]
    axis = separation / np.linalg.norm(separation)
    rf, loose, *_ = field(data["ties" + b], axis)
    print(
        "projected separation (au), radial change (au), radial control floors (arcsec)",
        np.linalg.norm(separation) * 321,
        radial[0] * 321,
        rf,
        rms(loose),
    )
    ties = data["ties" + b]
    matrix = np.linalg.lstsq(
        np.column_stack([ties[:, :2], np.ones(len(ties))]),
        ties[:, 5:7] - ties[:, :2],
        rcond=None,
    )[0]
    print("affine adjustment", separation @ matrix[:2] @ AXIS)
    np.testing.assert_allclose(scale, 632, atol=0.1)
    stamps = data["images" + b]
    frames = [data["early" + b], data["late" + b]]
    for j, arr in enumerate(frames):
        passing = np.flatnonzero(data[f"coverage{b}_{j}"].min(axis=1) >= 0.98)
        assert len(passing) == len(arr) == len(ids(b, j))
        assert (
            list(passing)
            == ({"212": [[29], [19, 27]], "470": [[1, 3, 5, 7], [0, 2, 4, 6]]}[b][j])
        )
    strict = native(stamps, frames, b)
    z = direct(frames, b)
    cross = (z[:, 0, :2] - z[:, 1, :2]) @ CROSS
    print("Individual detector transverse shifts", cross)
    if b == "212":
        np.testing.assert_allclose(cross, [-0.001496, -0.001318], atol=1e-5)
    raw = z[:, :, :2] @ AXIS
    gap = raw[:, 0] - raw[:, 1]
    print(
        "strict pairs",
        strict.round(5),
        "direct range",
        gap.min(),
        gap.max(),
        "overlap and corr minima",
        z[:, :, 3].min(),
        z[:, :, 2].min(),
        "axial mean",
        raw.mean(0),
    )
    assert np.isfinite(strict).sum() == (2 if b == "212" else 3)
    assert len(gap) == (2 if b == "212" else 16) and np.all(
        (gap > 0.099) & (gap < 0.113)
    )
    assert z[:, :, 3].min() > 0.72 and z[:, :, 2].min() > 0.92
    clean = [data[f"clean{b}_{j}"] for j in (0, 1)]
    z = direct(clean, b)
    clean_gap = (z[:, 0, :2] - z[:, 1, :2]) @ AXIS
    print(
        "DQ=0 detector closure",
        clean_gap.min(),
        clean_gap.max(),
        "minimum overlap, correlation",
        z[:, :, 3].min(),
        z[:, :, 2].min(),
    )
    assert len(clean_gap) == len(gap) and np.all(
        (clean_gap > 0.103) & (clean_gap < 0.119)
    )
    assert z[:, :, 3].min() > 0.62 and z[:, :, 2].min() > 0.93
    rival = gradient_test(stamps[7:9], b, fit[7:9, 0, :2])
    print("tilted emissivity, equal/free axial shift, fitted closure", rival)
    np.testing.assert_allclose(
        rival,
        {"212": [0.06584, 0.02943, 0.09617], "470": [0.03531, 0.01163, 0.10262]}[b],
        atol=0.0001,
    )
    if full:
        planted = mask_injections(stamps, clean, b)
        print(
            "DQ mask null and 128 mas injection range", planted.min(1), planted.max(1)
        )
        assert abs(planted - np.array([[0], [0.128]])).max() < err
        audit(stamps, b, closure[0], err)
    return closure[0], err


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate motions.csv")
    parser.add_argument(
        "--audit", action="store_true", help="also replay the injection tests"
    )
    args = parser.parse_args()
    with np.load("stamps.npz") as data:
        (a, u), (b, v) = [inspect(data, k, args.audit) for k in BANDS]
        assert abs(a - b) < 2 * np.hypot(u, v)
        wide, change, error = broad.inspect(data["broad"])
        assert all(flags(t[0], 7) == "pass" for t in wide)
        old, new = data["broad_dates"]
        interval = np.array([new[0] - old[1], new[1] - old[0]])
        predicted = interval * np.array([a, b]) / np.diff(data["mjd212"]).item()
        print("F444W predicted range", predicted, "observed", change, "floor", error)
        np.testing.assert_allclose([change[0], error], [0.01512, 0.03107], atol=0.0001)
        assert abs(change[0] - 0.017) < 2 * error
        for band, key, exp in [
            ("212", "images212", [0.0704, 0.1202]),
            ("470", "images470", [0.0976, 0.1207]),
            ("212", "intermediate", [0.0831, 0.1162]),
        ]:
            pairs = data[key] if key == "intermediate" else data[key][7:9]
            lo, hi = shape_range(pairs, band)
            print(key, "shape envelope", lo, hi)
            np.testing.assert_allclose([lo, hi], exp, atol=0.0001)
        check_csv(data, args.write)
    print(
        "PASS",
        "including injections" if args.audit else "",
        "— 30 measurements and 18 same-detector pairs.",
    )
