"""Cache-free release checks for CH Cyg. Run normally so assertions are enabled."""

import hashlib, os
from pathlib import Path
import numpy as np
import pandas as pd
from velocities import (
    bench,
    nights,
    offsets,
    SHORT,
    CIRC,
    LONG,
    remove,
    scan,
    wave,
    season,
)
from forecast import review, segment, rvs, rvuncertainty
from sky import read, plate, standard, profile, track, relative
from challenge import (
    control,
    sensitivity,
    properties,
    orientation,
    envelope,
    accretion,
    visual,
    hipcheck,
    trials,
    leave,
)

DIGEST = "9ea528039fa8076fbb5cd6de32929e1d2956ca8d5fdfc38c27e3a0db99091fb0"


def digest():
    h = hashlib.sha256()
    for name in (
        "chcyg.csv",
        "tcrb.csv",
        "egand.csv",
        "infrared.csv",
        "visits.csv",
        "standard.csv",
        "hip.csv",
        "comparison.csv.gz",
    ):
        raw = Path(name).read_bytes()
        h.update(raw if name.endswith(".gz") else raw.replace(b"\r\n", b"\n"))
    return h.hexdigest()


def close(x, y, tol=0.001):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def check():
    if not __debug__:
        raise RuntimeError("Assertions required, remove -O")
    os.chdir(Path(__file__).resolve().parent)
    assert digest() == DIGEST
    for name, expected in [
        ("egand", [482.817, 7.007, 1.335]),
        ("tcrb", [227.522, 23.806, 1.436]),
    ]:
        close(bench(name)[:3], expected)
    d = nights("chcyg")
    assert len(d) == 175
    review(d)
    t = d.hjd.values
    H = offsets(d.obs.values)
    for m, expected in [
        (SHORT, [2.7685, 2.4046, 0.8598]),
        (CIRC, [2.7685, 2.3512, 0.82]),
    ]:
        q, se, js = segment(t, d.rv.values, H, m)
        close(q[:3], expected)
        assert min(js[:, 3]) > 0
    close(
        rvs(),
        [
            [1.6483, 1.6188, 0.5094, 0.0966, 0.142, 1.008],
            [1.6483, 1.4691, 0.5585, 0.5589, 0.151, 0.7451],
        ],
    )
    rvuncertainty()
    close(standard(), 0.477)
    d = read()
    assert (len(d), int(d.n.sum()), int(d.nsupp.sum()), int((d.nagis >= 3).sum())) == (
        75,
        662,
        659,
        74,
    )
    assert (d.gate == 4).all() and not d.blend.any()
    print("G sine scan", scan(d.t.values, d.g_mag.values, np.ones((len(d), 1)))[0])
    H = plate(d)
    b, L = profile(d, H, SHORT, 0)
    close(b[5], 4.636, 0.003)
    P = np.linalg.solve(L, H)
    print("parallax and conditional error", b[5], np.sqrt(np.linalg.inv(P.T @ P)[4, 4]))
    for m, expected, annual, mass, angle in [
        (SHORT, [35.144, 0.112, 0.119], 0.163, 0.594, [223, 328, 231]),
        (CIRC, [25.254, 0.171, 0.133], 0.215, 0.850, [195, 2, 202]),
    ]:
        i, N = (146, 337) if m == SHORT else (138, 347)
        centers = np.array([53122.9, 53529.0, 53855.2])
        close(np.degrees(np.arctan2(*relative(centers, m, i, N))) % 360, angle, 0.5)
        close(properties(m)[2], mass, 0.002)
        table = sensitivity(d, m)
        close(table[0], expected, 0.01)
        assert table[:, 0].min() > 17
        years = leave(d, m)
        close(np.std(years) * np.sqrt(len(years) - 1), annual, 0.002)
        print("scale, excess cost over smooth")
        for scale in (-1, 0.5, 0.75, 1):
            print(scale, profile(d, H, m, scale)[0][0] - b[0])
        print("remaining signature RMS", np.std(remove(H, 4.64 * track(d, m))))
        o = orientation(d, m)
        assert o[0, 0] > 9 and o[1, 0] > 20 and o[2, 0] < -5
        envelope(d, m)
        _, change = visual(m)
        close(change, 6.01 if m == SHORT else 3.0, 0.08)
    accretion(d)
    s = control()
    assert (
        np.all(s[:, 1] == 1.0)
        and np.all(s[:, [3, 5]] < 0.5)
        and np.all(s[:, [4, 6]] > 0.7)
    )
    hd = hipcheck()
    close(hd[:4, 1], [110.273, 105.171, 109.344, 105.846], 0.005)
    stats, best = trials(d)
    close(stats[:, 1:], [[0, 8168, 28], [0, 8157, 42]], 1)
    assert abs(sum(best[1:] >= best[0]) - 267) <= 1
    print(
        "PASS — CH Cyg velocities, published sky predictions, rivals and recovery tests"
    )


if __name__ == "__main__":
    check()
