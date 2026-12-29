"""Cache-free replay. Use --audit for the original Hubble injections."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np

from checks import (
    PAIRS,
    angle_result,
    color_checks,
    detector_control,
    detector_pairs,
    detector_scores,
    field_wings,
    register,
    rotation,
    sample,
    sharp_edge,
    spikes,
    surface,
)
from measure import accepted, center, compare, images, injections, lane_profiles, outer


def check(x, expected, tol=0.001):
    np.testing.assert_allclose(x, expected, atol=tol, rtol=0)


def original(m):
    for i, point, err in [
        (0, [-0.622, 3.396, -4.018, 1.387], [1.6, 2.022, 2.017, 1.6]),
        (1, [1.38, 0.16, 1.22, 0.77], None),
        (2, [0.326, 1.128, -0.802, 0.727], [1.6] * 4),
        (3, [1.565, -1.642, 3.207, -0.039], [1.6, 2.972, 3.601, 1.6]),
    ]:
        a, b = map(m.get, PAIRS[i])
        d, e, jack, variants = angle_result(a, b)
        check(d, point, 0.012 if i == 1 else 0.003)
        if err is not None:
            check(e, err, 0.005)
        _, f, g = compare(a, b)
        rows = np.where(accepted(f) & accepted(g), g[:, :, 0] - f[:, :, 0], np.nan)
        print(
            PAIRS[i],
            "PA east, west, difference and mean",
            d,
            "errors",
            e,
            "jackknife",
            jack,
            "variants",
            variants,
            "all radial shifts (nan = rejected)",
            rows,
        )
        assert np.all(np.isfinite(variants))
        check(np.isfinite(rows[:, 6:]).sum(1), [6, 5 if i == 3 else 6], 0)


def calibrate(m):
    a = injections(m)
    base = a[a[:, 1] == 0, 2:]
    print(
        "Stationary single wing, paired differential, above 3 floors",
        np.sum(abs(base) > 4.8),
        np.sum(abs(base[:, 0] - base[:, 1]) > 4.8),
    )
    for d, expected, correct in [(0, 0.14, 48), (-4, -3.45, 48), (4, 4.04, 47)]:
        v = a[a[:, 1] == d, 2:]
        err = np.nanpercentile(abs(v - d), [68, 90])
        good = (np.sign(v) == np.sign(d)).sum() if d else np.isfinite(v).sum()
        print(
            "Injected (deg)",
            d,
            "median",
            np.nanmedian(v),
            "68,90% absolute error",
            err,
            "finite/same sign",
            good,
            "per wing",
            np.nanpercentile(abs(v - d), 68, axis=0),
            "differential",
            np.nanpercentile(abs(v[:, 0] - v[:, 1]), 68),
        )
        assert good == correct
        check(np.nanmedian(v), expected, 0.015)

    # Same-wing rotations above do not measure recovery of a bend.
    for pair, expect in [
        (("h18", "color"), (9, 45)),
        (("24f200w", "24f212n"), (7, 46)),
    ]:
        z = injections(m, opposing=True, pair=pair)
        for size, want in zip((2, 4), expect, strict=True):
            test = z[np.abs(z[:, 1]) == size]
            east, west = test[:, 2:].T * np.sign(test[:, 1])
            n = np.sum((east > 0) & (west < 0) & (east - west > 4.8))
            print(
                "Opposing shifts",
                pair,
                size,
                "each, recovered at floor",
                n,
                "of",
                len(test),
                "median difference",
                np.nanmedian(east - west),
            )
            assert n == want and len(test) == 48


def camera(m):
    with np.load("frames.npz") as data:
        f, rays, date = data["filename"], data["rays"], data["mjd"]
        assert len(np.unique(data["sha"])) == len(np.unique(f)) == 11
    assert rays.shape == (11, 4, 6, 10, 25) and sum(date < 60600) == 4
    value = detector_scores(rays, date)
    may = detector_scores(rays, date, date > 60070)
    print("Detector D and off-spike D, all and May only", value, may)
    check(value, [0.24448, 0.24799])
    check(may, [0.23475, 0.23483])
    pair = detector_pairs(rays, date)
    print("Single-frame pairs (insufficient coverage = nan)", pair)
    assert len(pair) == 28
    check(pair[np.isfinite(pair)], [0.22314, 0.23951, 0.23537, 0.25253])
    for depth in [0.0, 0.30]:
        truth, all_frames, one_pair = detector_control(m, rays, date, depth)
        print(
            "DQ mask test, input vs recovered",
            truth,
            all_frames,
            np.nanmin(one_pair),
            np.nanmax(one_pair),
        )
        check(truth, [0.2548 if depth else 0] * 2)
        check(all_frames, truth)
        assert np.array_equal(np.isfinite(one_pair), np.isfinite(pair))
        assert np.nanmax(abs(one_pair - truth[0])) < 0.005


def pattern(m):
    ref = outer(lane_profiles(m["h17"], m["h18"])[0])
    regs = register(m)
    for k, a in m.items():
        print(
            k,
            "center minus field (arcsec)",
            center(a) - regs[k],
            "sixfold phase, excess",
            spikes(a, regs[k]),
        )
    for i, (k, l) in enumerate(PAIRS):
        x, r, n, p, passed, e, w, t, s = sample(m, k, l)
        v, _ = lane_profiles(m[k], m[l])
        q = outer(v)
        print(
            k,
            l,
            "D rank/360 n+ pass floor sky scatter",
            x,
            r,
            p,
            passed,
            e,
            s,
            "width/flank variants",
            w,
            "registered, flank, global",
            t,
            "radial D",
            v[202],
            "inner median",
            np.nanmedian(v[202, :6]),
        )
        check(
            [x, e],
            [
                (0.234, 0.042),
                (-0.087, 0.058),
                (0.229, 0.038),
                (0.255, 0.144),
                (0.192, 0.046),
                (0.059, 0.113),
                (0.181, 0.054),
                (0.008, 0.266),
                (0.300, 0.232),
                (0.126, 0.052),
                (0.187, 0.147),
                (0.052, 0.140),
            ][i],
            0.001,
        )
        assert n == 360 and r == [3, 332, 4, 19, 3, 19, 3, 171, 29, 7, 6, 59][i]
        assert p == [6, 0, 6, 6, 6, 5, 6, 4, 6, 6, 6, 4][i] and passed == (
            i in [0, 2, 4, 6, 9, 10]
        )
        if i == 2:
            check(t, [0.218, 0.221, 0.202])
        if i in (2, 3, 4):
            corr = np.array([np.corrcoef(ref, np.roll(q, j))[0, 1] for j in range(360)])
            print(
                "Hubble alignment",
                corr[0],
                "at least as high",
                sum(corr >= corr[0]),
                "of 360",
            )
            check(corr[0], {2: 0.531, 3: 0.197, 4: 0.405}[i])
        if i in (0, 2):
            for shift in (0, 1.13, 2, 3, 4):
                model = rotation(m[k], shift)
                if i == 2 and shift in (2, 3):
                    sharp = sharp_edge(m[k], shift)
                    print("rotate measured edge over fixed texture", shift, sharp[202])
                    check(sharp[202], {2: 0.1545, 3: 0.2325}[shift])
                rms = [
                    np.sqrt(np.mean((q[lo:hi] - model[lo:hi]) ** 2))
                    for lo, hi in [(194, 211), (218, 241), (180, 256)]
                ]
                print("rotate", shift, model[202], "RMS near, far, full", np.array(rms))
                if i == 2 and shift == 3:
                    check([model[202], *rms], [0.224, 0.044, 0.142, 0.099])
    color_checks(m)


def main(audit):
    for name, digest in [
        (
            "shadow.npz",
            "d589ceb759cd10a7a38b551ab13dff4ef66de4f1589b8784b99c15d4ab1dd2af",
        ),
        (
            "frames.npz",
            "f7eeae2ddacf9ab8d034f154fb993e272dd0668743b702fc1ba0bbfa16a47fbc",
        ),
        (
            "images.csv",
            "940c0020c15ffa037d17971b5786ad4b9bfcf221e1f9a613469c43eda2d52e64",
        ),
    ]:
        f = Path(name)
        raw = (
            f.read_bytes()
            if name.endswith("npz")
            else f.read_text(encoding="utf8").encode()
        )
        assert sha256(raw).hexdigest() == digest, name
    scales = {
        row["label"]: float(row["scale"])
        for row in csv.DictReader(Path("images.csv").read_text().splitlines())
    }
    m = images()
    assert len(scales) == 18 and len(m) == 12
    original(m)
    pattern(m)
    camera(m)
    u, d = surface(m, scales)
    print("F210M sector medians in MJy/sr", u)
    check(u, [[6.60948, 3.7791, 2.13607], [7.37072, 5.22665, 2.21579]])
    for k, y, n in zip(
        ("tile13", "tile14", "tile21", "tile22", "tile23", "tile26"),
        (0.241, 0.251, 0.256, 0.241, None, None),
        (2, 2, 6, 6, 0, 0),
        strict=True,
    ):
        print(k, d[k])
        v = d[k][6:]
        assert np.isfinite(v).sum() == n
        if n:
            check(np.nanmedian(v), y)
    # Refit the geometry after an independent choice of image origins.
    for i, delta, jack in [
        (2, [0.239, 1.079, -0.841, 0.659], [0.306, 0.208, 0.457, 0.127]),
        (3, [1.538, -1.363, 2.902, 0.087], [0.497, 1.493, 1.983, 0.505]),
    ]:
        k, l = PAIRS[i]
        med, scatter, n = field_wings(m, k, l)
        check(n, [6, 6], 0)
        check(med, delta, 0.003)
        check(scatter, jack, 0.003)
        frozen, err, *_ = angle_result(m[k], m[l])
        envelope = np.maximum.reduce([err, scatter, abs(med - frozen)])
        check(envelope, err)
        print(k, "field origin, jackknife, expanded envelope", med, scatter, envelope)
    k, l = PAIRS[3]
    phase = spikes(m[l], register(m)[l])[0]
    q = outer(lane_profiles(m[k], m[l])[0])
    ahead = np.flatnonzero(q > q[202])
    near = abs((ahead - phase + 30) % 60 - 30) <= 5
    check(phase, 44.25)
    check([len(ahead), near.sum()], [18, 13], 0)
    print("F360M stronger rays within 5 degrees of later spikes", ahead[near])
    assert [bool(sample(m, *PAIRS[i])[4]) for i in (3, 4, 9)] == [False, True, True]
    if audit:
        calibrate(m)
    print(
        "PASS · EC 82 — geometry inconclusive, one of two withheld sector tests passed."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--audit", action="store_true")
    main(p.parse_args().audit)
