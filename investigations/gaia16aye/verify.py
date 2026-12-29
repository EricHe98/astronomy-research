"""Cache-free checks of the measurements quoted in README and JOURNAL."""

import argparse

import numpy as np

from calibration import ALL, SMOOTH, train
from lens import ERR, PAPER
from motion import ids, plate, tracks
from physics import imaged_separation, orbit_feedback, physical_check
from study import (
    calibrate,
    check,
    fit,
    hidden_peaks,
    light_test,
    observations,
    rival,
    test,
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--search",
        action="store_true",
        help="Repeat the exploratory global single-lens search.",
    )
    ap.add_argument(
        "--finite",
        action="store_true",
        help="Also test point-source error with VBMicrolensing.",
    )
    opt = ap.parse_args()
    a, d = observations()
    np.testing.assert_allclose(
        d["catalogue"], [1.7693167, 0.069200605, 83.244514, 65.12516]
    )
    assert len(a) == 112 and len(d["missing"]) == 7 and len(d["ground"]) == 469
    assert sum(len(d[f"field{i}"]) for i in range(48)) == 5269
    assert (a[:, 9:11] >= 3).all() and not a[:, 13:15].any() and np.all(a[:, 16] == 2)
    assert np.max(abs(d["g"][:, 4] + 5197.5 - a[:, 0])) * 86400 < 1.83
    sol = train(d["ground"])
    assert sol.success and abs(2 * sol.cost - 678.192) < 0.01
    np.testing.assert_allclose(sol.x, (SMOOTH - PAPER) / ERR, atol=0.003)
    out = calibrate(d)
    np.testing.assert_array_equal((out[:, :, 1] >= 25).sum(0), [0, 45, 48, 48])
    np.testing.assert_allclose(
        [out[:, 0, 1].max(), out[:, 0, 0].std(ddof=1)], [3.29, 0.297], atol=0.005
    )
    primary, blocks, exceed = check(a, d)
    np.testing.assert_allclose(
        [primary[k] for k in ("angle", "se", "gain", "chi", "fixed")],
        [3.15817, 0.16405, 370.63, 26.679, 27.198],
        atol=0.005,
    )
    assert exceed == 0 and blocks[:, 2].min() > 3 and blocks[:, 5].min() > 97
    np.testing.assert_allclose(blocks[:, 4], [0.117, 0.209, 0.171], atol=0.001)
    peaks = np.array(list(hidden_peaks(a)))
    np.testing.assert_array_equal(peaks[:3, 0], [21, 17, 9])
    np.testing.assert_allclose(
        peaks[1, 1:], [0.121, 1.5224, 1.547, 0.4203, 2.2082, 1.8112], atol=0.00055
    )
    light, jack, snr = light_test(a, d)
    np.testing.assert_allclose(
        light[[0, 1, 2, 7, 8, 9]],
        [0.22054, 0.21552, 0.22554, 2.09056, 2.02728, 0.06328],
        atol=0.00005,
    )
    np.testing.assert_allclose(
        jack[[0, 1, 2, 9]], [0.00545, 0.00890, 0.00889, 0.06330], atol=0.00005
    )
    np.testing.assert_allclose(snr, [1.3040, 2.4261], atol=0.0001)
    tr = tracks(a, SMOOTH)
    # Influence of the single rejected AF detector on the robust visit medians.
    bad = np.flatnonzero(a[:, 9] != a[:, 10])
    assert d["predicted_ids"][bad].tolist() == ["100475055698753033"]
    clipped = a.copy()
    clipped[bad, 7:9] = a[bad, 11:13]
    clip = fit(clipped, tr)
    assert abs(clip["angle"] - primary["angle"]) < 0.001
    print("drop rejected AF1", clip["angle"], clip["gain"], clip["chi"])
    i = primary["z"].argmin()
    retained = primary["info"] / np.sum((tr["D"] / primary["e"]) ** 2)
    np.testing.assert_allclose([3.04 * tr["D"][i], 3.04 * primary["z"][i], retained],
                               [-0.319, -1.908, 0.301], atol=0.001)
    assert primary["dof"] == 100
    # Test the literal Table 5 orbit with 25% baseline foreground, alongside
    # the brightness update. Neither fits a sky scale at the fixed score.
    unrefined = test(a, plate(a), tracks(a, PAPER, 0.25)["combined"])
    physical = test(a, plate(a), tr["combined"])
    day = np.bincount(
        ids(a[:, 0]), weights=primary["r"] * primary["z"] / primary["e"] ** 2
    )
    print(
        "Original and updated fixed costs, agreeing day groups",
        unrefined["fixed"],
        physical["fixed"],
        sum(day > 0),
    )
    assert sum(day > 0) == 48 and abs(unrefined["fixed"] - 34.376) < 0.005
    assert (
        abs(physical["fixed"] - 29.499) < 0.005
        and abs(physical["angle"] - 3.124) < 0.001
    )
    assert a[:, 9].sum() == 989 and (a[:, 9] == 9).sum() == 97 and a[:, 10].sum() == 988
    assert np.count_nonzero((a[:, 0] > 7460) & (a[:, 0] < 7970)) == 25
    assert abs(fit(a, tr, True)["gain"] - 232.485) < 0.01
    free, amp, _ = rival(a, tr, search=opt.search)
    pick = np.argmin(abs(a[:, 0] - 7659))
    predicted = 0.22 + 0.78 * tr["A"]
    baseline = np.linalg.lstsq(
        predicted[:, None] / d["g"][:, 0, None], np.ones(len(a)), rcond=None
    )[0][0]
    ratio = d["g"][pick, 0] / baseline
    print("7659 single cap and observed ratio", amp[pick], ratio)
    assert 51.2 < free < 51.3 and amp[pick] < 1.08 and ratio > 5.2
    err, sky, speed, best = physical_check(a, d, out, primary, blocks)
    assert abs(err - 0.371) < 0.001 and best[0] > 260
    np.testing.assert_allclose(
        sky[[0, 2]], [[-16.02, -16.66], [-37.03, -37.93]], atol=0.01
    )
    np.testing.assert_allclose(speed[[0, 1, 6], 2], [147.51, 92.25, 26.68], atol=0.01)
    feedback, linked = orbit_feedback(a, primary["angle"])
    np.testing.assert_allclose(
        feedback[:, :4],
        [
            [3.04055, 2.90029, 3.15817, 26.679],
            [3.15817, 2.78164, 3.10530, 32.061],
            [3.03894, 2.90201, 3.15767, 26.665],
        ],
        atol=0.001,
    )
    assert abs(feedback[-1, 4] - 27.189) < 0.002
    np.testing.assert_allclose(linked[1, 2:], [50.96, 225.50], atol=0.01)
    lights = imaged_separation(primary["angle"])
    np.testing.assert_allclose(lights[:, 2], [52.81, 52.96, 53.31], atol=0.01)
    assert abs(lights[1, 3] - 225.5) < 0.01
    print("G contrast, lens offset from blended centroid",
          -2.5*np.log10(.22/.78), .78*lights[1, 2])
    if opt.finite:
        from calibration import finite
        from lens import predict
        from motion import coords

        for p in (SMOOTH, PAPER, ALL):
            t = a[:, 0]
            offset = coords(a)
            mp, y = predict(t, offset, p)[:2]
            mf, z = finite(t, offset, p, 1.0e-5, True, 0.5)
            ang = 3.04 * np.linalg.norm(z - y, axis=1).max()
            print(
                "finite max shift mas",
                ang,
                "fractional magnification",
                np.max(abs(mf / mp - 1)),
            )
            assert ang < (0.001 if p is SMOOTH else 0.004)
    print(
        "PASS: 112 positions, 48 controls, 3.158 mas, 53 mas southwest in August 2027."
    )


if __name__ == "__main__":
    main()
