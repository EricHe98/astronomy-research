"""Offline replay from compact, calibrated measurements. Run with assertions enabled."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from crossings import combine, evaluate
from halo import (
    RCB,
    astrometry,
    detector_checks,
    field_checks,
    forecasts,
    matched_scans,
    photofit,
    skew_test,
    widths,
)
from screen import injection, masks, score

ARCHIVE = "observations.npz"
PRIMARY = {"R CrB", "V0854 Cen", "SU Tau", "V CrA"}


def archive_check():
    from obtain import rebuild

    with TemporaryDirectory() as d:
        path = Path(d) / ARCHIVE
        rebuild(path)
        with np.load(ARCHIVE) as a, np.load(path) as b:
            assert set(a.files) == set(b.files)
            for key in a.files:
                if a[key].dtype.kind in "US":
                    np.testing.assert_array_equal(a[key], b[key])
                else:
                    np.testing.assert_allclose(
                        a[key], b[key], rtol=1e-7, atol=1e-7, equal_nan=True, err_msg=key
                    )
        print("Rebuilt all summary arrays from public products.")


def eligible(row):
    return (
        row.get("deep", 0) >= 6
        and row["bright"] >= 12
        and row["days"] >= 3
        and row.get("condition", np.inf) < 10
    )


def check(db, details):
    index = json.loads(db["index"].item())
    assert len(index) == len({q["source_id"] for q in index}) == 94
    assert [
        sum(q["type"] == k for q in index) for k in ("RCB", "RCB:", "LPV", "CEP", "benchmark")
    ] == [34, 17, 24, 12, 7]
    null = []
    amplitudes = []
    ledger = []
    for i, rec in enumerate(index):
        name = rec["name"]
        bench = rec["type"] == "benchmark"
        z = db[rec["source_id"]]
        assert len(z) <= rec["n_ast"] and z.shape[1] == 20 and np.all(np.diff(z[:, 0]) >= 0)
        x = combine(z, floor=0.15 if bench else 0.5)
        row = dict(
            **rec,
            records=len(z),
            used=len(x),
            agis_used=len(combine(z, True)),
            flagged_any=int((x[:, 18:20].sum(1) > 0).sum()),
        )
        if not bench:
            row.update(score(z))
            row["eligible"] = eligible(row)
            if i >= 51:
                trial = injection(x, seed=3856 + i - 51)
                if trial is not None:
                    null.append(trial)
                if row["eligible"]:
                    amplitudes.append(row["gain"])
        if bench or rec["type"] == "CEP":
            y = evaluate(x)
            row.update(
                dict(
                    zip(
                        "inv_mas inv_pa inv_gain inv_flips half1 half2".split(),
                        y[[3, 4, 5, 9, 12, 13]],
                        strict=True,
                    )
                )
            )
            if bench and details:
                print(name, y.round(4))
            if name == "VW B":
                assert np.isnan(y[12:]).all()
            if name == "AW Per":
                assert y[9] == 0 and np.all(abs(y[[4, 12, 13]] - 85) < 6) and y[5] > y[10]
            if rec["type"] == "CEP":
                assert y[9] > 81
        ledger.append(row)
    total = np.sum(null, axis=0)
    assert len(null) == 9
    lpv = [
        combine(db[row["source_id"]], floor=0.5)
        for row in ledger
        if row["type"] == "LPV" and row["eligible"]
    ]
    print(
        "LPV eligible minimum G, gate 4 count",
        min(a[:, 11].min() for a in lpv),
        sum(sum(a[:, 16] == 4) for a in lpv),
    )
    assert len(lpv) == 9 and not any((a[:, 16] == 4).any() for a in lpv)
    z = combine(db["6105050171636586752"], floor=0.5)
    print(
        "V854 Cen G range, gates, sky coefficients and gain",
        z[:, 11].min(),
        z[:, 11].max(),
        np.unique(z[:, 16]),
        photofit(z)[0],
        photofit(z, "zero")[1] - photofit(z)[1],
    )
    np.testing.assert_allclose(db["source"], [0.71709, 0.12832, 8.5212], atol=0.0001)
    np.testing.assert_array_equal(total[:, 2], [83, 178, 418, 2610, 4491, 4608])
    np.testing.assert_array_equal(total[1:, 3], [82, 260, 2441, 4447, 4608])
    tail = max(amplitudes)
    assert abs(tail - 23.257) < 0.001
    print("Nine eligible control schedules. Injected scale / gain >25 / also within 30 deg")
    print(np.c_[null[0][:, 0], total[:, 2:4]])
    for i, b in enumerate(ledger):
        if b["type"] == "benchmark":
            code = "benchmark"
        elif i >= 51:
            code = "pulsator control"
        elif b.get("used", 0) < 12 or b.get("bright", 0) < 12:
            code = "insufficient reference"
        elif b["deep"] < 6 or b["days"] < 3:
            code = "insufficient faint sampling"
        elif not b["eligible"] or b["train_condition"] >= 10:
            code = "unstable axes"
        elif b["gain"] <= tail:
            code = "below empirical ceiling"
        elif b["test_gain"] <= 0:
            code = "failed forecast"
        else:
            raise AssertionError(b)
        b["disposition"] = code
        if "flips" in b:
            b["rank_p"] = (1 + b["flips"]) / 8193
            b["alt_rank_p"] = (1 + b["blend_flips"]) / 8193 if "blend_flips" in b else np.nan
    d = pd.DataFrame(ledger)
    assert sum(d.iloc[:51].eligible) == 11
    assert set(d.loc[d.disposition == "failed forecast", "name"]) == {"V CrA", "R CrB"}
    primary = d[d.name.isin(PRIMARY)]
    assert len(primary) == 4
    print(
        primary[
            [
                "name",
                "used",
                "deep",
                "days",
                "gain",
                "flips",
                "test_gain",
                "blend_gain",
                "blend_flips",
                "blend_test_gain",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(d.iloc[:51].disposition.value_counts())
    r = primary.loc[primary.source_id == RCB].iloc[0]
    np.testing.assert_allclose(
        [r.gain, r.test_gain, r.blend_gain, r.blend_test_gain],
        [793.596, -1059.349, 2401.532, 579.742],
        atol=0.001,
    )
    assert r.flips == 3 and r.blend_flips == 0
    return d


def run(a):
    if not __debug__:
        raise RuntimeError("Run without -O")
    if a.archive_check:
        archive_check()
    np.set_printoptions(precision=5, suppress=True)
    with np.load(ARCHIVE) as db:
        ledger = check(db, a.details)
        x, coef, dual, sm, jk = astrometry(db, a.details)
        j, vis, near, center, sz, pc, sig, days, cap = widths(db, x, coef, a.details)
        skew, alt, geo = skew_test(x, db["images"], db["ref"], coef, vis, days, cap)
        np.testing.assert_allclose(1000 * dual, [6.057, 27.066, -0.763, 11.760], atol=0.001)
        np.testing.assert_allclose(jk * 1000, [5.581, 3.725, 0.523, 2.148], atol=0.001)
        assert 0.89 < sm[0] < 0.91 and abs(photofit(x, "two")[1] - 32.876) < 0.001
        assert len(db["ref_ids"]) == 16 and len(x) == 117 and len(j) == 25 and len(set(days)) == 8
        np.testing.assert_allclose(
            [*sz, cap, pc[0, 0, 1], pc[1, 0, 1]],
            [65.0547, 59.3486, 55.7895, 15.1612, 0.71359, 0.83795],
            atol=0.0001,
        )
        assert 60 < geo[0] < 63 and 105 < geo[1] < 109
        y, u, t = forecasts(x)
        diag = matched_scans(db, x, a.details)
        np.testing.assert_allclose(
            diag,
            [
                6,
                19,
                32,
                9.49844,
                6.82227,
                99.71762,
                9.68886,
                5.72888,
                12.81794,
                4.80523,
                9.52858,
                0.39832,
            ],
            atol=1e-5,
            rtol=0,
        )
        controls, med = field_checks(db, x, *diag[1:3], details=a.details)
        np.testing.assert_allclose(
            controls,
            [
                [16, 16, 16, -0.085193, 0.111963],
                [16, 16, 16, -0.082298, 0.101623],
                [6, 7, 3, -0.082696, -0.040085],
                [6, 7, 3, -0.070442, -0.026921],
            ],
            atol=1e-6,
            rtol=0,
        )
        test = detector_checks(db, x, y)
        np.testing.assert_allclose(test[:4, 0], [2605.34, 2366.67, 2075.92, 2583.71], atol=0.01)
        np.testing.assert_allclose(near, alt[0][0], atol=1e-6)
        use = masks(x)[2] & masks(x)[4]
        assert use.sum() == 7
        np.testing.assert_allclose(
            [np.sum(((y - m)[use] / x[use, 4]) ** 2) for m in [u, t]],
            [1190.71785, 146.22777],
            atol=0.0001,
        )
        assert abs(np.max(abs(skew)) - 0.04) < 0.015
        assert db["ref"].shape == (1960, 13)
        assert len(db["hst"]) == 54 and len(db["band"]) == 111
        from alternatives import aperture_limits, certificate, critical_date, speed_checks

        # Independent time alignment and matching count after the transit-ID join.
        ref, plate = db["ref"], db["ref_ast"]
        for star, date, _, field, *_ in ref:
            assert (
                np.sum(
                    (plate[:, 0] == star)
                    & (plate[:, 8] == field)
                    & (abs(plate[:, 1] - date) < 1.0e-7)
                )
                == 1
            )
        matches = sum(
            np.sum(
                (abs(ref[:, 1] - x[k, 0]) <= 1) & (ref[:, 2] == row[1]) & (ref[:, 3] == x[k, 17])
            )
            for row, k in zip(db["images"], j, strict=True)
        )
        assert matches == 312
        c = critical_date(db, x)
        assert (len(c), len(np.unique(c[:, 1])), sum(c[:, 2] >= 1), sum(c[:, 2] == 2)) == (
            22,
            8,
            11,
            3,
        )
        np.testing.assert_allclose([min(c[:, 4]), max(c[:, 4])], [-0.09328, 0.10032], atol=1.0e-5)
        print("Critical group reference range (mas)", c[:, 4].min(), c[:, 4].max())
        assert abs(certificate(x) - 15.006366) < 0.00001
        print(
            "Orbital-only test at 1.4 kpc. Four non-AGIS crossings drive this bound. AGIS-only is 0.775 solar, see --details. Full sample:",
            certificate(x),
        )
        if a.details:
            speed_checks(db, x)
            caps = aperture_limits(
                db["pc_pixels"], db["hst"], db["band"], np.percentile(x[:, 11], 10)
            )
            print("Hubble point-light limits: radius, separation, caps at 25/45/65/85 mas", caps)
            np.testing.assert_allclose(
                caps[:, 3],
                [13.825, 15.961, 20.298, 20.469, 8.973, 14.781, 17.065, 23.088, 26.130, 20.802],
                atol=0.002,
            )
        if a.figure:
            from chart import plot

            plot(
                a.figure,
                x,
                (y, u, t),
                j,
                vis,
                near,
                center,
                pc,
                sig,
                days,
                skew,
                alt,
                diag[1:3],
                med,
            )
        # Keep source IDs exact, round only the human-readable export.
        ledger = ledger.drop(columns=["train_dot", "blend_train_dot"])
        if a.table:
            ledger.to_csv(a.table, index=False, float_format="%.6g", lineterminator="\n")
        path = Path("ledger.csv")
        if path.exists() and (not a.table or Path(a.table).resolve() != path.resolve()):
            expected = pd.read_csv(path, dtype={"source_id": str})
            pd.testing.assert_frame_equal(
                expected, ledger, check_dtype=False, rtol=1.0e-5, atol=1.0e-6
            )
    print("Verified the full roster, controls, astrometry, Gaia profiles and Hubble comparison.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure")
    parser.add_argument("--table")
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--archive-check", action="store_true")
    run(parser.parse_args())
