"""Offline replay from the archived eclipse windows, timings and sky coordinates."""

from pathlib import Path
import numpy as np
from timing import normalize, reference, batch, measure
from calibrate import calibration, stress
from contrasts import (
    summary,
    envelope,
    physics,
    historical,
    ground_test,
    sensitivities,
    table,
    compare104,
)
from astrometry import geometry, scan, read, audit

ROOT = Path(__file__).resolve().parent
TRAIN = [
    "DE16",
    "DE22",
    "DE23",
    "DE49",
    "DE49f",
    "RR3",
    "RR4",
    "RR5",
    "RR30",
    "RR30f",
    "RR32",
    "RR32f",
]
TEST = ["DE76", "RR97", "RR97q", "RR98q"]


def inputs():
    with np.load(ROOT / "photometry.npz", allow_pickle=False) as z:
        return {
            k: normalize(np.vstack([z[k], z[k + "_flux"]]), z[k + "_median"])
            for k in z.files
            if "_" not in k
        }


def run(data, verbose=False):
    shape = reference(data, TRAIN)
    keys = TRAIN + TEST
    r = (
        batch(data, keys, shape)
        if verbose
        else {k: measure(data[k], k, shape[k[:2]]) for k in keys}
    )
    for key in TEST[2:]:
        r[key]["err"] = max(
            3.0, abs(r["RR97q"]["time"] - r["RR97"]["time"]), r[key]["err"]
        )
    return r, shape


if __name__ == "__main__":
    data = inputs()
    calibration(data)
    r, shape = run(data, True)
    # Lock individual sector values, rather than only the final contrasts.
    expected = [
        -234.27,
        -244.03,
        -247.61,
        -291.52,
        -293.69,
        -0.33,
        -0.67,
        -0.82,
        -2.99,
        -2.86,
        -2.78,
        -2.77,
        -364.44,
        37.62,
        39.84,
        41.42,
    ]
    assert [v["n"] for v in r.values()] == [
        54,
        62,
        49,
        50,
        50,
        60,
        68,
        79,
        74,
        74,
        80,
        80,
        43,
        133,
        114,
        99,
    ]
    np.testing.assert_allclose([v["time"] for v in r.values()], expected, atol=0.04)
    np.testing.assert_allclose(shape["DE"], [1802.09, 89.92], atol=0.09)
    np.testing.assert_allclose(shape["RR"], [716.79, 101.57], atol=0.09)
    from timing import start

    for star in ["DE", "RR"]:
        eligible = 0
        retained = 0
        for key in TRAIN + TEST:
            if not key.startswith(star) or key.endswith(("q", "f")):
                continue
            (t0, p), _ = start(key)
            ep = (data[key][0] - t0) / p
            count = len(
                np.unique(np.rint(ep[abs((ep - np.rint(ep)) * p * 86400) <= 3860]))
            )
            print("within window", key, r[key]["n"], count)
            eligible += count
            retained += r[key]["n"]
        print("timing denominator", star, retained, eligible)
    stress(data, r, shape)
    historical()
    compare104(r)
    d = table()
    np.testing.assert_allclose(
        d[d.paper == "BAV96"].time, [86.96, -350.59, -363.25], atol=0.015
    )
    g, _, speed = ground_test()
    np.testing.assert_allclose([g[0], g[1], speed], [-21.85, -335.70, 7.99], atol=0.025)
    bench = scan(read("benchmark"))[0]
    print("HD 33636", bench)
    assert abs(bench[1] / 2117.3 - 1) < 0.10
    for star in ["DE", "RR"]:
        ep, obs, errors, slope, s, models, z = summary(star, r)
        print(
            "model ranges", star, {k: v.round(2) for k, v in envelope(star, ep).items()}
        )
        print("physical", star, physics(star, ep, slope))
        audit(star)
        v, err = geometry(star, ep)
        worst = sensitivities(star, r)
        expect = (
            [-13.29, 3.299, -4.05, 1.99, 2.60]
            if star == "DE"
            else [7.764, 0.734, 10.58, 3.035, 2.273]
        )
        np.testing.assert_allclose([slope, s, z, v, err], expect, atol=0.04)
        assert abs(slope) > 3 * worst
    print(
        "Passed eclipse timing, independent ground checks and astrometric sensitivities."
    )
