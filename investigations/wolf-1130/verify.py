"""Numerical replay using only compact products in this directory."""

import json
import numpy as np
import pandas as pd
from sky import get, ROOT, P, REF, field, fit, blind, perspective
from forecast import forecast
from joint import DATA, IDS, NAMES, PERIODS, PRIMARY, RIVAL, RAW, VEL, velocity, Orbit
from checks import (
    cross_forecast,
    sensitivity,
    profiles,
    independent_min,
    repeat_null,
    individual,
    period_diagnostic,
    slope_test,
)
from ground import nights, lightfit
from light import seasons, locate, reserved, tide, angle

GRID = np.arange(0.30, 1.551, 0.001)


def close(a, b, e=1e-5):
    np.testing.assert_allclose(a, b, atol=e, rtol=0)


def calibration():
    assert len(RAW) == 2501 and not RAW.duplicated(["source_id", "transit_id"]).any()
    d = get("standard")
    peak = blind(d)[0]
    assert (
        len(d) == 68
        and abs(1 / peak[0] - 1 / 10.594724) < 1 / np.ptp(d.mjd.to_numpy())
        and peak[1] > 25
    )
    close(peak[:2], [10.592629, 628.374], 0.001)
    c = field()
    assert len(c) == 24 and not (c.gain >= 25).any()
    close([c.gain.max(), c["axis"].max()], [8.069, 9.175], 0.001)
    print("Benchmark P, gain", peak[:2], "\nField tests at fixed period")
    print(c.round(4).to_string(index=False))
    passed = c.iloc[:, -4:].sum().to_numpy()
    close(passed, [2837, 2698, 2944, 2832], 0)
    print("Pass / within 20% out of 3072 at 0.40 then 0.69 mas", passed)
    frozen = json.loads((ROOT / "prediction.json").read_bytes())
    r = forecast()
    assert r.keys() == frozen.keys() and r["labels"] == frozen["labels"]
    for k, v in r.items():
        if k != "labels":
            close(v, frozen[k], 1e-6)
    d = get("wolf")
    rivals = blind(d)[:2]
    close(rivals[:, 0], [0.49670513, 0.49414379], 1.0e-6)
    gain35 = fit(d, y=d.al.to_numpy() - perspective(d), floor=0.35)[-1]
    assert r["gain"] > 25 and gain35 > 47 and r["exceed_and_total"] == [0, 2047]
    print(
        "Uncorrected sky-only Wolf forecast",
        r["prediction"],
        "semester errors",
        r["delete_error"],
    )
    print(
        "Two strongest peaks (days, improvement)",
        rivals[:, :2],
        "fixed-period gains",
        r["gain"],
        gain35,
    )
    v, err, d = velocity(0)
    lag = (v[1] - r["prediction"][-1] + 0.25) % 0.5 - 0.25
    close(lag * P * 1440, -4.13, 0.01)
    assert abs(v[0] - r["prediction"][5]) < r["delete_error"][5]
    print("IGRINS offset (minutes modulo half-period)", lag * P * 1440)


def corner(i):
    # Simultaneously change instrument scale, star mass, optical dilution and floor.
    grid = np.array(DATA["models"][IDS[i]])
    o = Orbit(i)
    z = o.profile(
        GRID,
        primary={0: 0.35, 3: 0.32}[i],
        scale=0.82,
        light=np.interp(GRID, grid[:, 1], grid[:, 4]),
    )
    j = np.argmin(z["cost"])
    return (
        GRID[j],
        (z["cost"][np.argmin(abs(GRID - RIVAL[i]))] - z["cost"][j]) / 0.35**2,
    )


def roster():
    assert DATA["field"]["nearest"] > 8 and DATA["field"]["nearest_G"] > 19
    nss = DATA["catalogs"]
    assert len(nss["nss_two_body_orbit"]) == 4
    assert all(
        r["source_id"] != IDS[3]
        for k, rows in nss.items()
        if k.startswith("nss")
        for r in rows
    )
    for i in range(4):
        o = Orbit(i)
        v, err, d = velocity(i)
        assert len(o.d) == [77, 80, 61, 116][i] and not o.d.blend.any()
        assert o.d.n.sum() == [682, 705, 541, 1013][i]
        assert len(d) == [40, 39, 14, 24][i]
        for key, s in VEL[VEL.name == NAMES[i]].groupby("inst"):
            assert np.array_equal(
                np.floor(REF + (s.cycle + s.phase) * PERIODS[i]), s.day
            )
            assert abs(s.dv.mean()) < 1e-6 and (s.err > 0).all()
            print(
                NAMES[i],
                key,
                len(s),
                s.day.nunique(),
                "days, K, phase, offset, rms",
                velocity(i, key)[0].round(5),
            )
        close(v[0], [121.51554, 51.52588, 35.13239, 125.32756][i], 0.0001)
        assert repeat_null(i) == (0, 2047 if i < 2 else 1023)
        independent_min(i)
        if i == 1:
            other = Orbit(1, period=14.7136)
            close(other.r.std(), 4.65888, 0.0001)
            print("G 203-47 older clock RMS", other.r.std())
        modes, splits, jack, bounds = sensitivity(i)
        joint = modes["joint"]
        close(
            [o.gain, o.free[0], joint[0], joint[4]],
            [
                [145.37, 0.4863, 0.631, 41.8755],
                [54424.73, 9.69347, 0.595, 0.0451],
                [175.34, 0.50121, 0.620, 0.0232],
                [147.23, 0.36029, 0.745, 9.9859],
            ][i],
            0.006,
        )
        close(
            bounds,
            [
                [0.522, 0.737, 0.469, 0.815],
                [0.577, 0.622, 0.575, 0.623],
                [0.533, 0.714, 0.476, 0.788],
                [0.643, 0.874, 0.577, 0.960],
            ][i],
            0.0011,
        )
        assert all(abs(splits[k][0] - joint[0]) < 0.06 for k in splits)
        print(
            "Free sky, gain, residual RMS, no-orbit parallax",
            o.free.round(5),
            o.gain,
            o.r.std(),
            o.single,
        )
        print(
            "Required and nominal light at rival, stellar angular radius, aligned v sin i, node (rad)",
            individual(i),
        )
        for name, m in modes.items():
            print(
                name,
                "mass / tilt / size / excess / rival gap / fixed-M1 bands",
                m.round(4),
            )
        print("Semester omissions and jackknife", jack, "mass bands incl. M1", bounds)
        print("Variants", {k: np.round(v, 4).tolist() for k, v in splits.items()})
        print(
            "Light and velocity stresses",
            {k: v.round(4).tolist() for k, v in profiles(i).items()},
        )
        if i in (0, 3):
            close(corner(i), (0.890, 2.64347) if not i else (1.029, 0.000025), 0.001)
            print(
                "Combined adverse mass, rival gap",
                corner(i),
                "tidal prefactors",
                tide(i, joint[0]),
                tide(i, RIVAL[i]),
            )
            print(
                "Rival gaps at 0.35, 0.82 and with free scale",
                joint[4] * (0.2 / 0.35) ** 2,
                modes["attenuation"][4],
                modes["shape"][4],
            )
        if i == 3:
            delta = o.profile([0.64])["cost"][0] / 0.04 - joint[3]
            close(delta, 1.944, 0.002)
            print(
                "LHS 0.64 penalty",
                delta,
                "Winters M1=0.290",
                o.best(grid=GRID, primary=0.29)["m"],
            )


def phase_test():
    times, obs, pooled, alt, tess, both, locked, period = slope_test()
    h = reserved()
    # The difference between two angles at independent seasons has two errors.
    # Extrapolation from two points has weights -r and 1+r.
    r = (times[3] - times[2]) / (times[2] - times[1])
    training = 3 * np.array([1, np.hypot(r, 1 + r)])
    z = (obs[-1] - h["predictions"]) / np.hypot(training, h["scatter"])
    return times, obs, training, z


def variability():
    t = seasons()
    assert len(t) == 15
    d = pd.read_csv(ROOT / "harmonics.csv")
    assert d.digest.nunique() == 15 and (d.kept <= d.n).all()
    print(
        "Harmonic averages, ppt\n",
        d.groupby(["star", "sector"])[["c1", "s1", "c2", "s2", "sap_c2"]]
        .mean()
        .round(4),
    )
    loc = locate()
    assert loc.shape[0] == 4 and max(loc[:, 2]) < 0.24 and min(loc[:, 3]) > 1.4
    print("Source checks", loc.round(3))
    h = reserved()
    assert h["quality"] and h["nb"] == 11 and h["n"] == 9124
    close(h["angles"], [16.191, 16.096, 16.263], 0.001)
    close(h["offset"], [0.122, 1.690], 0.001)
    close(h["miss"], [4.465, -3.737], 0.001)
    times, obs, pooled, alt, tess, both, locked, period = slope_test()
    a, b = nights()
    dates = np.unique(a[:, 2])
    assert len(dates) == 176 and a[:, 3].sum() == 7553

    def direction(s):
        return angle(*np.linalg.solve(s[:5, :5], s[:5, 8])[-2:])

    se = np.std([direction(b[a[:, 2] != j].sum(axis=0)) for j in dates]) * np.sqrt(
        len(dates) - 1
    )
    close(se, 2.625, 0.001)
    print(
        "MEarth by telescope",
        [lightfit(a[a[:, 0] == k], b[a[:, 0] == k])[-1] for k in (2, 6)],
    )
    print("MEarth pooled", pooled, "detrended", alt, "phase delete-date error", se)
    print("Reserved S73", h)
    _, _, training, z = phase_test()
    close(obs, [-15.421, 2.701, 21.219, 16.096], 0.001)
    close(z, [3.157, -2.204], 0.01)
    const = np.sum(((obs[1:] - np.mean(obs[1:])) / 3) ** 2)
    close([const, tess[-1], both[-1], locked[-1]], [20.32, 4.859, 5.118, 8.257], 0.015)
    close(period, [2.256, 0.246, 0.596], 0.002)
    rv = period_diagnostic()
    close(rv, [0.257, 26.001, 26.083, 31.062], 0.002)
    print(
        "Times",
        times,
        "angles",
        obs,
        "forecast uncertainties",
        training,
        "combined residuals",
        z,
    )
    print(
        "TESS fixed cost", const, "line, all four, through RV epoch", tess, both, locked
    )
    fc = cross_forecast()
    close(fc[:2, 1], [2461420.734892, 2461420.756911], 1.0e-6)
    close(fc[1, 2:], [31.7081, 7.266, 54.107], 0.001)
    for pp, epoch, dt, sc, rvdiff in fc:
        print(
            f"Red-to-blue P={pp:.9f} d BJD(TDB) {epoch:.6f}, shift {dt:.2f} min, period-only scale {sc:.2f} min, speed difference {rvdiff:.2f} km/s"
        )
    print("Period changes (microdays), sky penalty", period, "velocity profile", rv)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions for replay")
    calibration()
    roster()
    variability()
    print(
        "PASS | 4 binaries, 24 field controls, the Wolf 1130 forecast and reserved LHS 1817 test"
    )
