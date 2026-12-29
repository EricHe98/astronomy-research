"""Recompute the complete measurement with no archive access or hidden cache."""

import argparse
import json
from pathlib import Path

import numpy as np
from bundle import BUNDLE, HERE, read, read_nods, rebuild
from calibrate import calibrate
from checks import split, study
from forecast import LOCK, PERIODS, encode, fit, mixture, moments, published
from moments import assess
from nods import audit_nods
from period import nights, reserve_lock
from simulate import simulations

EVIDENCE = HERE / "evidence.json"


def compare(a, b, path=""):
    if isinstance(a, dict):
        assert a.keys() == b.keys(), path
        for k in a:
            compare(a[k], b[k], path + "/" + k)
    elif isinstance(a, list):
        assert len(a) == len(b), path
        for j, (x, y) in enumerate(zip(a, b)):
            compare(x, y, path + f"/{j}")
    elif type(a) is float:
        # H-alpha and retrospective drift use finite-difference optimization.
        # Linux and Windows differ by up to 0.000057 km/s in that control.
        tol = 1.0e-4 if "/ha/" in path or "/trend/" in path else 1.0e-6
        assert np.isclose(a, b, rtol=1.0e-9, atol=tol), (path, a, b)
    else:
        assert a == b, (path, a, b)


def audit(rows):
    q = json.loads(LOCK.read_text())
    d = published()
    assert len(d) == 27
    for group, dates in q["dates"].items():
        compare(dates, [r["mjd"] for r in rows if r["group"] == group], group)
    t = np.array(sum(q["dates"].values(), []))
    for p in PERIODS:
        b, _, chi, r = fit(d, p)
        y, s = moments(mixture(d, p, t))
        result = dict(coeff=b, old_chi=chi, old_rms=np.sqrt(np.mean(r**2)), residual=r, mu=y, s=s)
        compare(q["predictions"][str(p)], json.loads(encode(result)), str(p))
    v = nights(rows, cut=["bridge", "new"])
    r = reserve_lock(v, np.array(q["dates"]["reserve"]))
    compare(json.loads((HERE / "reserve.json").read_text()), json.loads(encode(r)), "lock2")


def run(src, extended):
    spectra = read(src)
    assert len(spectra) == len(set(x["file"] for x, _ in spectra)) == 39
    rows = [assess(h, a) for h, a in spectra]
    assert all(x["passed"] for x in rows if x["group"] != "old")
    assert sum(not x["passed"] for x in rows) == 3
    for r in rows:
        if r["passed"]:
            assert max(r["missing"]) <= 0.3
    audit(rows)
    print("Both dated forecast locks reproduced.")
    nods = audit_nods(read_nods(src), spectra)
    result = study(rows, spectra, nods)
    b = result["reserve"]
    assert len(nights(rows)) == 21
    assert 11 < b["modern"]["score"] - b["459"]["score"] < 12
    assert b["annual"]["score"] > b["modern"]["score"]
    assert b["459"]["distance"] > 20 and b["502"]["distance"] > 40
    assert all(np.all(np.sign(x["half"]) == i) for x, i in zip(rows[-4:], [1, 1, -1, -1]))
    assert 76 < result["fundamental"]["gain"] < 77
    assert result["mask_check"]["unflagged"]["gain"] > 40
    widened = result["mask_check"]["nod_floor"]
    assert widened["gain"] > 30
    ff = widened["forecasts"]
    assert ff["modern"]["score"] - ff["459"]["score"] < 9
    assert widened["endpoint_sigma"][1] > 100
    trend = result["mask_check"]["trend"]["original"]
    np.testing.assert_allclose(trend["train"]["prediction"], [189.5,130.6,-41.3,-121.5],atol=.05)
    assert abs(trend["all"]["chi"] - 15.634) < .001 and abs(ff["464"]["distance"] - 4.884)<.001
    laws = result["mask_check"]["trend"]["symmetric"]["rivals"]
    keys = ("period", "log_period", "frequency")
    train = [laws[k]["through_2024"] for k in keys]
    np.testing.assert_allclose([r["chi"] for r in train], [12.502, 10.969, 10.923], atol=.001)
    np.testing.assert_allclose([laws[k]["test_2025"][0] for k in keys], [.018, 1.732, 5.476], atol=.001)
    assert [sum(np.sign(r["prediction"]) == [1, 1, -1, -1]) for r in train] == [4, 3, 2]
    future = [laws[k]["through_2025"] for k in keys]
    np.testing.assert_allclose([r["prediction"][3] for r in future], [-192.947, -41.488, 95.021], atol=.002)
    from period import predictive_test
    for r in future:
        assert np.linalg.eigvalsh(r["correlation"]).min() > 0
        assert predictive_test(r, r["prediction"])[0] == 0
    np.testing.assert_allclose(predictive_test(future[0], future[2]["prediction"])[0], 9.495, atol=.002)
    result["measurements"] = rows
    result["nods"] = nods
    for i in (0, 1, 6, 7):
        for values in result["nods"][i]["velocities"].values():
            assert all(x is not None and (x > 0 if i < 2 else x < 0) for x in values)
    if extended:
        result["noise"] = calibrate(spectra[:16])
        result["simulations"] = simulations(*split(nights(rows)))
    return json.loads(encode(result)), spectra


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--figure", type=Path)
    parser.add_argument(
        "--archive",
        type=Path,
        help="Download public products to rebuild an independent, new window bundle here",
    )
    parser.add_argument("--export", type=Path, help="Write an extended run to a new file")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification requires assertions, use Python without -O")
    if args.archive:
        rebuild(args.archive)
    data, spectra = run(args.archive or BUNDLE, args.extended or args.export)
    if args.export:
        print("Writing new reference. Use a separate run to verify.")
        with args.export.open("x", encoding="utf8") as f:
            json.dump(data, f, allow_nan=False, separators=(",", ":"))
            f.write("\n")
    else:
        ref = json.loads(EVIDENCE.read_bytes())
        if not args.extended:
            del ref["noise"], ref["simulations"]
        if args.archive:
            stamps = 0
            for expected, actual in zip(ref["measurements"], data["measurements"], strict=True):
                assert expected["file"] == actual["file"]
                assert expected["stable_sha256"] == actual["stable_sha256"], actual["file"]
                # The new raw digest stays in the new bundle for provenance.
                if expected["sha256"] != actual["sha256"]:
                    assert expected["delivery_stamp"] and actual["delivery_stamp"]
                    expected["delivery_stamp"] = actual["delivery_stamp"]
                    stamps += 1
                    expected["sha256"] = actual["sha256"]
            for reader in (read, read_nods):
                for (_, a), (_, b) in zip(reader(), reader(args.archive), strict=True):
                    assert np.array_equal(a, b, equal_nan=True)
            print(f"Exact arrays. {stamps} product(s) differ only in ESO hotfly delivery stamps.")
        compare(ref, data)
    from period import series
    table = series(published(), nights(data["measurements"]))
    table["symmetric_sigma"] = data["mask_check"]["trend"]["symmetric"]["sigma"]
    assert table.to_csv(index=False, float_format="%.5f", lineterminator="\n") == Path("velocities.csv").read_text()
    from period import scan
    broad = table.assign(sigma=table.symmetric_sigma)
    reset = scan(broad, split=True)
    np.testing.assert_allclose([reset["p"], reset["chi"]], [457.8, 37.133], atol=.001)
    for key in ("fundamental", "harmonic"):
        x = data[key]
        print(
            key,
            "shared minus separate",
            round(x["gain"], 2),
            "early / late (days)",
            round(x["old"]["p"], 1),
            round(x["modern"]["p"], 1),
        )
    if args.figure:
        from figure import render

        render(data, spectra, args.figure, read_nods(args.archive or BUNDLE))
    print(
        "Exported" if args.export else "Verified",
        len(data["measurements"]),
        "spectra, 48 nights including the published data.",
        "Full simulations." if args.extended or args.export else "",
    )
