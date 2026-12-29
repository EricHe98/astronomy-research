"""Offline replay. No network access, no archive cache."""

import argparse
import csv
from pathlib import Path

import numpy as np

from checks import calibrate, test_background, timing_checks
from edges import events, load, run
from obtain import SECTORS, file
from physics import forecasts, geometry, published_shapes
from stats import compare, season, stats


def ledger(d, x, write):
    path = Path("events.csv")
    cols = [
        "width",
        "mid_shift",
        "in_out",
        "in_half",
        "in_ppm",
        "in_rms",
        "out_out",
        "out_half",
        "out_ppm",
        "out_rms",
    ]
    label = ["star", "sector", "cycle", "btjd", "status"] + [
        p + "_" + k for p in ("sap", "pdc") for k in cols
    ]
    rows = []
    for k, stream in d.items():
        for i, mid, *_ in events(k, stream):
            y = x.get((*k, i))
            values = [""] * 20 if y is None else [f"{v:.6f}" for v in y[1:]]
            rows.append(
                [
                    str(k[0]),
                    str(k[1]),
                    str(i),
                    f"{mid:.8f}",
                    "coverage" if y is None else "fit",
                    *values,
                ]
            )
    if write:
        with path.open("w", newline="") as out:
            csv.writer(out, lineterminator="\n").writerows([label, *rows])
    with path.open() as src:
        ref = list(csv.reader(src))
    assert ref[0] == label and len(ref) == len(rows) + 1
    for a, b in zip(ref[1:], rows, strict=True):
        assert a[:5] == b[:5]
        if b[4] == "fit":
            np.testing.assert_allclose(
                np.array(a[5:], float), np.array(b[5:], float), atol=2.0e-4, rtol=0
            )
        else:
            assert a == b
    for name, n, m in [("K", 111, 92), ("F", 37, 33), ("T", 72, 61), ("H", 121, 106)]:
        assert (
            sum(z[0] == name for z in rows) == n and sum(k[0] == name for k in x) == m
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--write",
        action="store_true",
        help="regenerate events and planted-shadow ledger",
    )
    p.add_argument(
        "--audit",
        action="store_true",
        help="also recompute all 28 injection experiments",
    )
    args = p.parse_args()
    d = load()
    with open("manifest.csv") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len(d) == 23 and set(d) == {
        (tag, s) for tag, secs in SECTORS.items() for s in secs
    }
    for row in rows:
        assert (
            row["product"] == file(row["star"], int(row["sector"]))
            and len(bytes.fromhex(row["science_sha256"])) == 32
        )
    x = run(d)
    ledger(d, x, args.write)
    st = stats(x)
    for (a, s), (n, m, e) in st.items():
        print(a, s, n, np.round(m[[0, 1, 2, 11]], 4), e[[1, 11]].round(3))
    for tag, expected in {
        "K": [-2.693, 0.684, -2.938],
        "H": [0.717, 2.314, -0.631],
        "T": [10.252, 2.575, 9.545],
    }.items():
        v, u = compare(st, tag)
        np.testing.assert_allclose([v[1], u[1], v[11]], expected, atol=0.002)
        print(tag, "SAP difference, error, PDC difference", v[1], u[1], v[11])
    delta = compare(st, "K")[0][1]
    early = season(st, "K", [14, 15])[0][1]
    assert all(st["K", s][1][1] < early for s in (75, 82))
    np.testing.assert_allclose(
        [st[a, s][1][1] for a in ("K", "F") for s in (75, 82)],
        [208.514, 207.919, 208.176, 207.798],
        atol=0.002,
    )
    v = np.stack([a for k, a in x.items() if k[0] == "K"])
    print("half-length lower bounds", np.sum(v[:, [4, 8]] <= 10.45001, axis=0))
    keep = {k: y for k, y in x.items() if k[0] == "K"}
    omit = [
        compare(stats({j: a for j, a in keep.items() if j != k}), "K")[0][1]
        for k in keep
    ]
    print("deleting one transit", min(omit), max(omit))
    import shadow

    shadow.verify(audit=args.audit)
    err, baseline = timing_checks(d, x)
    path = Path("injections.csv")
    if args.write or args.audit:
        result = calibrate(d)
        if args.write:
            np.savetxt(
                path,
                result,
                delimiter=",",
                fmt=["%.4f", "%d", "%d", "%.6f", "%.6f", "%d", "%.6f", "%.6f", "%.6f"],
                header="db_per_year,phase_percent,n,sap_delta,sap_error,both_shorter,pdc_delta,pdc_error,released_delta",
                comments="",
            )
    ref = np.loadtxt(path, delimiter=",", skiprows=1)
    assert ref.shape == (28, 9)
    if args.write or args.audit:
        np.testing.assert_allclose(result, ref, atol=2e-4, rtol=0)
    floor = test_background(ref, delta)
    err = max(floor, err)
    broad = max(err, baseline)
    print("Shortening / uncertainty, broad and operational", -delta / broad, -delta / err)
    np.testing.assert_allclose([-delta / broad, -delta / err], [2.94, 3.94], atol=.01)
    assert 3 * broad >= -delta > 3 * err and abs(err - 0.684) < 0.002
    shifts = published_shapes()
    print("4.76 yr change, working shape, Jones geometry, Ahlers ratio", shifts)
    np.testing.assert_allclose(shifts, [-3.240, -3.225, -3.251], atol=.002)
    if args.audit or args.write:
        m = forecasts()
        np.testing.assert_allclose(
            early + m[-2:, 0] - m[:2, 0].mean(), [207.87, 207.43], atol=0.01
        )
        geometry(delta, err)
        from checks import rivals

        rivals(st)
    print(
        f"PASS | 92/111 crossings, endpoint shift {delta:+.3f} +/- {err:.3f} min, null RMS {floor:.3f} min"
    )


if __name__ == "__main__":
    main()
