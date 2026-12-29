"""Replay the timing contrast from the retained data without any archive cache."""

import argparse
import csv
from pathlib import Path

import numpy as np
from astropy.time import Time

from archive import load
from calibrate import FLOOR, calibration, curvature, random_patterns
from clockfit import BROAD, MIN, SHARP, M, P, align, basis, correction
from timing import IDS, audit, companion, evaluate, histories, interval_period


def measurements(out, write):
    f, t, _w, lag, test, block, err, stress, regions, comparisons = out
    rows = []
    for idx, m in enumerate(f):
        for j, band in enumerate((SHARP, BROAD)):
            off, corr, scale, *_ = align(f[0].z, m.z, band, True)
            rows.append(
                [
                    int(IDS[idx][1:]),
                    band[0],
                    band[1],
                    m.time.min(),
                    t[idx],
                    m.time.max(),
                    len(m.time),
                    sum(m.ok),
                    off,
                    block[idx, j],
                    max(block[idx, j], FLOOR[j]),
                    corr,
                    scale,
                ]
            )
    path = Path("timings.csv")
    if write:
        with path.open("w", newline="") as fp:
            wr = csv.writer(fp, lineterminator="\n")
            wr.writerow(
                [
                    "sector",
                    "lo",
                    "hi",
                    "first_btjd",
                    "mean_btjd",
                    "last_btjd",
                    "n_good",
                    "n_fit",
                    "advance_min",
                    "block_min",
                    "sector_floor_applied_min",
                    "correlation",
                    "amplitude_scale",
                ]
            )
            wr.writerows([[round(float(v), 8) for v in r] for r in rows])
    values = np.loadtxt(path, delimiter=",", skiprows=1)
    np.testing.assert_allclose(values, rows, atol=2e-5, rtol=1.0e-8)
    for idx, ref in ((1, 0.99946), (2, 0.99881)):
        best = align(f[0].z, f[idx].z, full=True)
        assert abs(best[1] - ref) < 1e-5 and best[4] < 0.52
    np.testing.assert_allclose(lag[1:, 0], [-53.37127, -60.25765], atol=0.0001)
    np.testing.assert_allclose(test, [0.21859, -0.69270, 0.24605, 0.18170], atol=0.0001)
    np.testing.assert_allclose(
        [curvature(t), *err, stress], [7.86341, 0.91028, 3.64112, 1.27390], atol=0.0001
    )
    assert max(abs(comparisons[:, 0])) < 0.31
    np.testing.assert_allclose(comparisons[2, :2], [0.1804, -1.0968], atol=0.00015)
    assert max(regions[12]) < 2.1 and min(regions[12]) > -3.1
    laws, fourth = histories(t)
    np.testing.assert_allclose(laws, [15.53, 6.59, 7.86], atol=.005)
    assert abs(fourth - 5.33) < .005
    assert abs((correction(t)[1] - correction(t)[0])*MIN - lag[1,0] - 61.49) < .005
    assert abs(test[0] - test[1]) < 2 * np.hypot(stress, err[1])
    assert abs(interval_period(t, lag[-1, 0]) - 1.53875837) < 2.0e-8


def reference_frame(t, w):
    from astropy import units as u
    from astropy.constants import c
    from astropy.coordinates import SkyCoord, get_body_barycentric

    direction = SkyCoord(85.234877, -1.5071824, unit="deg")
    sun = get_body_barycentric("sun", Time(2457000, t, format="jd", scale="tdb"))
    offsets = (direction.cartesian.dot(sun) / c).to_value(u.s)
    print("BJD minus HJD seconds, contrast", offsets, w @ offsets)
    assert abs(w @ offsets) < 1.2


def pixels(packed):
    for k in IDS:
        target, other = packed[k + "_xy"]
        v = packed[k + "_pixels"]
        z = (v[:, 3:33] + 1j * v[:, 33:]).T
        xy = v[:, :2]

        def center(band, z=z, xy=xy):
            b = z[band[0] - 1 : band[1]]
            total = b.sum(1)
            scores = (total.conj() @ b).real / np.vdot(total, total).real
            return scores @ xy

        fine = center(SHARP)
        low = center(BROAD)
        mid = np.average(xy, axis=0, weights=v[:, 2])
        d = np.linalg.norm(fine - [mid, low, target, other], axis=1)
        print(
            k, "narrow center", fine, "distance px to median, broad, WCS, neighbor", d
        )
        assert d[0] < 0.1 and d[1] < 0.12 and d[2] < 0.5 and d[3] > 1.4


def gaia(packed, out):
    f, t, _, lag, *_ = out
    v = packed["gaia"]
    assert len(v) == 77
    for j in [0, 3, 6]:
        raw, y, e = v[:, j : j + 3].T
        finite = np.isfinite(raw + y + e) & (y > 0) & (e > 0)
        for limit in (np.inf, 0.003):
            ok = finite & (e / y < limit)
            bt = Time(2455197.5, raw[ok], format="jd", scale="tcb").tdb.jd - 2457000
            a = (bt - t[0]) / (t[1] - t[0])
            base = (bt - M) / P + lag[1, 0] / MIN * a
            delta = (
                correction(bt)
                - correction(t[0])
                - a * (correction(t[1]) - correction(t[0]))
            )
            flux = (y[ok] / np.median(y[ok]) - 1) * 1.0e6
            results = []
            for x in (base - a, base, base + a, base + delta):
                model = (basis(x) @ f[0].z).real
                corr = np.corrcoef(flux, model)[0, 1]
                design = np.c_[np.ones(len(bt)), model]
                coef = np.linalg.lstsq(design, flux, rcond=None)[0]
                results.append([corr, np.std(flux - design @ coef)])
            r = np.array(results)
            print(
                "Gaia",
                ("G", "BP", "RP")[j // 3],
                len(bt),
                "r & RMS ppm (-1,steady,+1,curved)",
                r.round(4),
            )
            if j == 0:
                assert len(bt) == (76 if np.isinf(limit) else 61)
                assert r[1, 0] > 0.81 and max(abs(r[[0, 2], 0])) < 0.08


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    data = load()
    result = audit(data, evaluate(data))
    reference_frame(result[1], result[2])
    measurements(result, args.write)
    with np.load("series.npz", allow_pickle=False) as evidence:
        pixels(evidence)
        gaia(evidence, result)
        rows = companion(evidence["sky"], result[1], result[2], result[4][0])
        np.testing.assert_allclose(
            rows[:3, [1, 4, 5]],
            [
                [0.7765, 0.3212, 0.4795],
                [1.2147, 0.9199, 1.8144],
                [1.8972, 5.7871, 8.5998],
            ],
            atol=0.0002,
        )
    if args.audit:
        f, t, *_ = result
        trials = calibration(data)
        law = curvature([t[0], t[1], 4360])
        r = (4360 - t[0]) / (t[1] - t[0])
        e = np.linalg.norm([r - 1, r, 1]) * FLOOR[0]
        # Reproduce the historical injection gate, not a forecast uncertainty.
        passing = (trials[:, :, 1:] > 3 * e) & (
            abs(trials[:, :, 1:] - law) < 2 * np.hypot(e, 0.32)
        )
        assert passing.sum(1).tolist() == [[0, 128], [0, 126]]
        rms = np.sqrt(np.mean((trials[:, :, 1:] - [0, law]) ** 2, axis=1))
        assert rms.max() < 0.833
        for other in f[1:]:
            q = random_patterns(f[0].z, other.z)
            print("phase null", q)
            assert q[2] == 0 and q[0] > 0.998 and q[1] < 0.93
    print(
        "PASS — three HD 37776 visits, two clocks, 2026 forecast and independent cycle check"
    )
