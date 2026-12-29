"""Run from this directory. The baseline run uses only Python, NumPy and SciPy."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from assess import benchmark, comparison, detrend, measure, signal, trials
from controls import phase_check, physics, simulations, tilt, timing, travel_speed, velocities
from eclipses import DAY
from orbits import centers, clocks, fit, forecast, reflex


def unpack(file):
    raw = {}
    for s in (13, 39, 66, 76, 91, 92, 93):
        z = file[f"v{s}"]
        a = np.full((10, z.shape[1]), np.nan)
        a[[0, 1, 2, 3, 7, 9]] = z
        assert np.all(np.diff(a[0]) > 0)
        raw[f"v{s}"] = a
    return raw


def images(photo):
    for s in [91, 92, 93]:
        im = photo[f"image{s}"]
        cat = photo[f"stars{s}"]
        Y, X = np.indices(im.shape[1:])
        offset = np.stack([X, Y], -1) - cat[0, :2]
        keep = np.linalg.norm(offset, axis=-1) < 2.55
        a = im[:, keep]
        center = a @ offset[keep] / a.sum(1, keepdims=True)
        delta = np.linalg.norm(center[1] - center[0])
        print(
            s, "field vs missing pixels", round(delta, 4), "QLP seconds", photo[f"time{s}"].round(2)
        )
        assert delta < 0.05 and 9.2 < cat[1, 4] < 9.3 and np.max(photo[f"time{s}"]) < 3.1
        neighbor = cat[1:, 3][cat[1:, 4] < 2.55 * 21]
        ratio = np.nansum(10 ** (-0.4 * (neighbor - cat[0, 3])))
        print("Neighbors and summed RP / target", len(neighbor), ratio)
        assert len(neighbor) == 18 and abs(ratio - 0.18372) < 1e-4
        assert np.min(neighbor) > 11.5


def ledger(e, models):
    ok = (e[:, 0] >= 91) & (e[:, 12] == 1)
    v = e[ok]
    # All plotted models get exactly the same projection, including the delay alone.
    parts = [detrend(v, v[:, 3])]
    for name, x in models.items():
        lt, dyn, _ = signal(v, x)
        if name == "Joint":
            parts.append(detrend(v, lt))
        parts.append(detrend(v, lt + dyn))
    fig = np.full((len(e), len(parts)), np.nan)
    fig[ok] = np.column_stack(parts)
    return np.column_stack([e, e[:, 2] + e[:, 3] / DAY, fig])


HEADER = "sector half_cycle ref_BJD_minus_2400000 oc_min formal_min halfwidth_min depth exponent depth_error scatter flank_coverage outlier_frac accepted n small_shift_min large_shift_min linear_shift_min wider_shift_min QLP_shift_min sigma_min fit_BJD_TDB_minus_2400000 plot_oc_min travel_min joint_min gaia_min zasche_min".split()


def write_table(path, z):
    if path.resolve() == Path("times.csv").resolve() and path.exists():
        raise ValueError("Write a new table elsewhere and compare before replacing.")
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEADER)
        for row in z:
            w.writerow(["" if np.isnan(x) else f"{x:.8f}".rstrip("0").rstrip(".") for x in row])


def component_signs(d, x):
    # Positive RV means receding. A negative slope at conjunction
    # means this star is pulled toward us by the one in front.
    from eclipses import T, P

    t, i, _, _, use = centers(d)
    phase = (t - T) * (2*np.pi/P)
    design = np.column_stack([np.ones(len(t)), np.sin(phase), np.cos(phase)])
    inner = d[:, [2, 4]] - reflex(t, x)[0][:, None]
    for inst, expected in [(0, [-119.79, 111.78]), (1, [-114.45, 107.21])]:
        keep = use & (i == inst)
        beta = np.linalg.lstsq(design[keep], inner[keep], rcond=None)[0]
        print("CHIRON" if inst == 0 else "Gaia", "sine and cosine, km/s", beta[1:].round(3))
        np.testing.assert_allclose(beta[1], expected, atol=0.01)
        # The faster component is the lighter star, even on deleting a night.
        for night in np.unique(np.floor(t[keep])):
            sel = keep & (np.floor(t) != night)
            a, b = np.linalg.lstsq(design[sel], inner[sel], rcond=None)[0][1]
            assert -a > b > 0


def test_spectra(spec):
    d = spec["rv"]
    t, i, rv, var, ok = centers(d)
    assert sum(ok & (i == 1)) == 26 and sum(ok & (i == 0)) == 64 and len(d) == 93
    assert np.all(var[ok] > 0)
    x, cost = fit(d)
    component_signs(d, x)
    np.testing.assert_allclose(
        [*x[:5], cost],
        [143.89312, 59792.10765, 0.45893, 198.81169, 13.50392, 38.6649],
        atol=0.0003,
        rtol=0,
    )
    # Check the sign and normalization of light travel against spectroscopic velocities.
    tau = lambda offset: reflex(t + offset, x)[1]
    np.testing.assert_allclose(
        (tau(0.001) - tau(-0.001)) / 0.002 * 299792.458 / DAY, reflex(t, x)[0], atol=1.0e-6
    )
    assert np.std((rv - reflex(t, x)[0] - x[5 + i.astype(int)])[ok]) < 2
    p = Path("forecast.json").read_bytes().replace(b"\r\n", b"\n")
    assert (
        hashlib.sha256(p).hexdigest()
        == "5356493c79114f7a347582cdb8cf923f8028b703b6713cd0f5298b610671cf3d"
    )
    frozen = json.loads(p)
    models = clocks(spec)
    for name, x in models.items():
        np.testing.assert_allclose(x, frozen[name]["p"], rtol=0, atol=2.0e-5)
        np.testing.assert_allclose(forecast(x), frozen[name]["cycles"], rtol=0, atol=1.0e-4)
    # The committed full-precision elements define the tests, even across SciPy versions.
    return {name: np.asarray(frozen[name]["p"]) for name in models}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--details",
        action="store_true",
        help="also repeat RV, phase, geometry and selection stresses",
    )
    p.add_argument("--figure", type=Path)
    p.add_argument("--table", type=Path)
    a = p.parse_args()
    spec = np.load("spec.npz")
    models = test_spectra(spec)
    photo = np.load("photometry.npz")
    raw = unpack(photo)
    images(photo)
    b = benchmark(raw["v76"], photo["bench"])
    print("benchmark", b.round(4))
    np.testing.assert_allclose(b, [31, 29, 28, -0.487, 0.581, 0.99096], atol=0.004)
    e = measure(raw)
    for s, n, k in [
        (13, 15, 1),
        (39, 15, 10),
        (66, 15, 10),
        (91, 14, 9),
        (92, 14, 11),
        (93, 14, 11),
    ]:
        sub = e[e[:, 0] == s]
        assert len(sub) == n and sum(sub[:, 12] == 1) == k
    table = ledger(e, models)
    if a.table:
        write_table(a.table, table)
    with open("times.csv") as f:
        assert next(csv.reader(f)) == HEADER
        ref = np.genfromtxt(f, delimiter=",")
    assert table.shape == ref.shape == (87, len(HEADER))
    np.testing.assert_array_equal(table[:, [0, 1, 12, 13]], ref[:, [0, 1, 12, 13]])
    np.testing.assert_allclose(
        table[:, [2, 20]], ref[:, [2, 20]], rtol=0, atol=2e-6, equal_nan=True
    )
    # At the time bound, the rejected S13 fit has an ill-conditioned covariance.
    # Relax only those two uncertainty cells, never centers, decisions or accepted fits.
    edge = (ref[:, 0] == 13) & (ref[:, 1] == -365) & (ref[:, 12] == 0)
    assert edge.sum() == 1 and np.isclose(abs(ref[edge, 3]).item(), 129.6)
    loose = edge[:, None] & np.isin(HEADER, ["formal_min", "sigma_min"])
    np.testing.assert_allclose(table[loose], ref[loose], atol=0.01, rtol=0)
    np.testing.assert_allclose(table[~loose], ref[~loose], atol=0.002, rtol=1.0e-6, equal_nan=True)
    v = table[(table[:, 0] >= 91) & (table[:, 12] == 1)]
    assert 763 not in e[e[:, 0] >= 91, 1] and not set([768, 769]) & set(v[:, 1])
    v = v[:, :20]
    x = models["Joint"]
    lt, dy, _ = signal(v, x)
    # Retrospective physical veto, in km/s. Test the observed velocities
    # independently by instrument using only the velocity pairs.
    spans = np.array([2 * fit(spec["rv"], inst=i)[0][4] for i in (0, 1)])
    print("CHIRON and Gaia separate full velocity spans (km/s)", spans.round(3))
    np.testing.assert_allclose(spans, [27.059, 26.162], atol=0.003)
    speed, rate = travel_speed(v, np.column_stack([v[:, 3], lt, lt + dy]))
    print("change of apparent velocity (km/s): data, travel, total", speed.round(2))
    np.testing.assert_allclose(speed, [[-57.44, 14.30, -56.81], [-67.80, 14.76, -65.51]], atol=0.02)
    np.testing.assert_allclose(travel_speed(v, v[:, 2] - 60800)[0], 0, atol=1e-8)
    print("minimum worst sector bias for joint travel alone (min)",
          (abs(speed[:, 0] - speed[:, 1]) / rate).round(2))
    # At the sole APOGEE epoch even the extreme forecasts nearly coincide.
    apo = [float(reflex(58264.847, orb)[0]) for orb in models.values()]
    np.testing.assert_allclose(apo, [7.634, 7.571, 6.694], atol=0.002)
    for (key, orb), expected in zip(models.items(), [0.2242, 1.1658, 2.3322], strict=True):
        l, b, _ = signal(v, orb)
        r = comparison(v, v[:, 3], l, b)
        print(key, "fixed RMS, min", round(r[5], 4))
        assert abs(r[5] - expected) < 0.002
    np.testing.assert_allclose(
        comparison(v, v[:, 3], lt, dy),
        [1.0354, 2819.22, 20.307, 17.034, 2.6411, 0.2242, 0.2053],
        rtol=0.001,
        atol=0.001,
    )
    for mask in [v[:, 1] % 2 == 0, v[:, 1] % 2 == 1, v[:, 10] > 0.90, v[:, 1] != 783]:
        u = comparison(v[mask], v[mask, 3], lt[mask], dy[mask])
        assert 0.99 < u[0] < 1.06 and u[4] > 2.5 and u[5] < 0.30
    np.testing.assert_array_equal(simulations(raw, v, lt, dy), [1, 0, 0])
    np.testing.assert_allclose(
        tilt(raw, v, models, a.details),
        [29, 1.0417, 1.0364, 0.8314, 0.2266, 0.7010, 0.9968, 1.7211],
        rtol=0, atol=0.001,
    )
    if a.details:
        np.testing.assert_array_equal(simulations(raw, v, lt, dy, rv_order=False), [1, 0, 0])
        trials(e, models)
        missed = timing(v, raw, x)
        np.testing.assert_allclose(missed, [-1.215, 0.038, 0.281], atol=0.004)
        phase_check(v, x)
        velocities(spec["rv"], v, models)
        physics(raw, e, v, x)
    if a.figure:
        from plot import render

        render(a.figure, photo, raw, table, spec["rv"], models)
    print(
        "PASS | 90 RV pairs, 87 eclipse windows, 31/42 test times. Fixed RMS 2.641 to 0.224 min."
    )


if __name__ == "__main__":
    main()
