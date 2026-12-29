"""Cache-free numerical checks of the timing experiment."""

from pathlib import Path
from hashlib import sha256
import numpy as np
from orbits import STAR, predictions
from eclipses import times, find_period
from compare import series, differences, test, empirical, scheduled
from calibrate import recovery
from common import DV, curvature
from sensitivity import (
    stress,
    resample,
    rivals,
    classical,
    short_waves,
    velocities,
    external,
    short,
    joint,
)

HERE = Path(__file__).resolve().parent


def load():
    with np.load(HERE / "evidence.npz", allow_pickle=False) as record:
        return dict(record)


def scales(K, T, P):
    D = differences(K, T, P)
    a = np.array([test(np.delete(D, j, 0))[5] for j in range(len(D))])
    return test(D), np.std(a) * np.sqrt(len(a) - 1)


def data(d, n, split=False, **kwargs):
    K = series(times(n, d[f"lc{n}"], "lc"))
    r = times(n, d[f"tess{n}"], "tess", split=split, **kwargs)
    return (
        K,
        stress(r, d["cal"], d[f"fake{n}"]) if split else series(r, d["cal"]),
        d[f"motion{n}"],
    )


def early(d, n):
    # The original pilot used local errors, before the later Kepler floor.
    r = times(n, d[f"lc{n}"], "lc")
    K = series(r)
    K.e = np.array([row["err"] for row in r if row["status"] == "ok"])
    a = []
    for k in (0, 1):
        u = (K.k == k) & (K.group <= 8)
        x = np.column_stack([np.ones(u.sum()), K.c[u]])
        a.append(np.linalg.lstsq(x / K.e[u, None], K.y[u] / K.e[u], rcond=None)[0])
    return a[0][1] - a[1][1]


def variants(d, n):
    for label, kw in [
        ("SAP", {}),
        ("PDC", dict(cor=True)),
        ("quadratic", dict(quad=True)),
        ("near", dict(window=2.0)),
        ("Kepler", dict(shape="kep")),
        ("uniform", dict(shape="flat")),
    ]:
        K, T, P = data(d, n, True, **kw)
        a, j = scales(K, T, P)
        b, s, g, e, h = curvature(K, T, P)
        yield label, np.r_[len(T.y), a[3:], j, b[-1] * DV, max(e, h) * DV]


def report(d, n):
    K, T, P = data(d, n, True)
    print(n, "early", early(d, n), "blind", find_period(*d[f"lows{n}"]))
    print("Kepler 1 min", short(K, d[f"sc{n}"]), "TESS 20 s", short(T, d[f"fast{n}"]))
    for j, x in variants(d, n):
        print(j, np.round(x, 3))
    print("RV published diff,sd", external(n))
    print("RV extracted", velocities(n, d[f"keck{n}"]))
    X, y, e, g, trend = joint(K, T, P)
    for s in np.unique(T.group):
        q = g == 100 + s
        print(
            s,
            np.round(
                [
                    np.average(y[q], weights=e[q] ** -2),
                    np.sum(e[q] ** -2) ** -0.5,
                    np.average(trend[q], weights=e[q] ** -2),
                ],
                1,
            ),
        )


def check_ground(d, n, K, T):
    from ground import sample, predictions_z, planet_z, ground, fitground

    Z = sample(n, d[f"ztf{n}"])
    P = [None, *d[f"extend{n}"]]
    for i, a in enumerate(P[1:]):
        b = d[f"motion{n}"][i + 1]
        assert np.max(abs(a[:, : b.shape[1]] - b)) < 0.05
    pred = predictions_z(Z, K, T, P)
    planet = planet_z(Z, K, P)
    for key, y in [("clock", pred), ("planet", planet)]:
        b, j, r = ground(n, Z, y)
        print(
            "ZTF",
            n,
            key,
            "count, costs, scale, local error, residual cost, shift and scale, year errors",
            np.round(b, 3),
            np.round(j[[3, 6]], 3),
        )
        expected = {
            34: {
                "clock": [119, 133.48, 133.23, 1.27],
                "planet": [119, 156.28, 132.84, 0.92],
            },
            35: {
                "clock": [121, 70.78, 74.13, 0.34],
                "planet": [121, 79.94, 70.26, 1.48],
            },
        }
        np.testing.assert_allclose(b[:4], expected[n][key], atol=0.025)
        if key == "planet":
            assert np.min(r[:, 1] - r[:, 2]) > 5
            for opt in [
                dict(shape="red"),
                dict(shape="flat"),
                dict(duration=0.99),
                dict(duration=1.01),
                dict(offset=15.0),
            ]:
                a = fitground(n, Z, y, **opt)
                print(key, opt, np.round(a[[1, 2, 3]], 3))
                assert a[1] > a[2]
        elif n == 35:
            assert b[1] < b[2] and b[3] < 3 * max(b[4], j[3])
            for k in (0, 1):
                m = Z[:, 2] == k
                p = fitground(n, Z[m], y[m])
                print("Separate ground clock", k, np.round(p[:5], 2))
                assert abs(p[3] - [0.08, 0.85][k]) < 0.03
        else:
            assert abs(b[6]) < 3 * max(b[7], j[6])


def profile_check(d, n, K, T, P):
    """Compare the one-second estimator to a separately calibrated profile width."""
    from sensitivity import recalibrate

    fake = d[f"width{n}"]
    f = recalibrate(fake)
    q = series(times(n, d[f"tess{n}"], "tess", split=True, profile_err=True))
    t = T.subset(np.ones(len(T.y), bool))
    new = np.maximum(f[q.k, 0], np.maximum(1.0, f[q.k, 1]) * q.e)
    assert np.array_equal(q.k, T.k) and np.array_equal(q.c, T.c)
    t.e = np.maximum(new, T.e)
    a, j = scales(K, t, P)
    D = differences(K, t, P)
    mock, _ = resample(K, t, P, fake)
    b, s, g, err, jack = curvature(K, t, P)
    print(
        "Profile",
        n,
        f,
        np.round(a, 4),
        np.round(D[:, 4:6], 2),
        "mock",
        mock,
        "jk",
        j,
        "accel",
        b[-1] * DV,
        max(err, jack) * DV,
    )
    return a


def checks(d, n):
    from sensitivity import recalibrate

    ix = n - 34
    report(d, n)
    cnt, p, gap, _ = find_period(*d[f"lows{n}"])
    assert (
        abs(p / STAR[n].binary[0] - 1) < 0.001
        and abs(gap - [10.545, 10.253][ix]) < 0.003
    )
    assert abs(early(d, n) - [4.616, 1.702][ix]) < 0.005
    for k in [0, 1]:
        a = recovery(d["cal"], n, k)
        print("Original recovery", k, np.round(a, 3))
        assert a[1] == [[82, 80], [78, 77]][ix][k]
    K, T, P = data(d, n)
    assert [len(K.y), len(T.y)] == [[88, 17], [119, 24]][ix]
    cal = d["cal"]
    plan = series(list(scheduled(n)), cal)
    sim = empirical(differences(K, plan, P), cal, n)
    print("Scheduled control test", sim)
    assert list(sim[:, 1]) == [[0, 16384], [1, 15834]][ix]
    for split in (False, True):
        K, T, P = data(d, n, split)
        D = differences(K, T, P)
        assert len(D) == 5
        a, j = scales(K, T, P)
        print("Separate sector intercepts", split, "season rows", np.round(D, 2))
        if not split:
            mock = empirical(D, cal, n)
        else:
            fake = d[f"fake{n}"]
            mock, season = resample(K, T, P, fake)
            print("Revised calibration", recalibrate(fake), season)
            np.testing.assert_allclose(
                mock[:, 2], [[0, 16384], [16, 13967]][ix], atol=2
            )
        e = max(a[-1], j, mock[0, 1 if split else 2])
        print(
            "Costs, gain, worst deletion, scale, formal error",
            np.round(a, 3),
            "adopted error",
            round(e, 3),
            "control",
            mock,
        )
        assert a[3] > 9 and a[4] > 0 and a[5] > 3 * e
        assert abs(a[3] - [[182.987, 37.443], [145.784, 17.772]][split][ix]) < 0.03
        assert abs(e - [[0.079, 0.196], [0.070, 0.253]][split][ix]) < 0.002
        if not split:
            b, *_ = curvature(K, T, P)
            assert abs(b[-1] * DV - [1.6, -29.6][ix]) < 0.12
    profile_stats = profile_check(d, n, K, T, P)
    assert abs(profile_stats[3] - [137.43, 17.98][ix]) < 0.1
    wave = short_waves(K, P)
    print("Short dynamics and classical/GR", wave, classical(n))
    np.testing.assert_allclose(
        wave[:3], [[105.91, 37.33, 0.838], [68.03, 47.04, 0.891]][ix], atol=0.02
    )
    print("Rival costs", rivals(K, T, P))
    for opt in [
        {},
        dict(mask=0, freemass=False),
        dict(mask=1, freemass=False),
        dict(step=True),
        dict(drift=True),
        dict(robust=False),
    ]:
        b, c, delta, e, j = curvature(K, T, P, **opt)
        print("Common clock", opt, np.round([b[-1] * DV, max(e, j) * DV, c, delta], 3))
        if not opt:
            assert abs(b[-1] * DV - [1.77, -29.95][ix]) < 0.03
    if n == 35:
        r = times(n, d["tess35"], "tess")
        z = times(n, d["tess35"], "tess", split=True)
        a, b = [
            next(row["sec"] for row in rr if row["cycle"] == 268 and row["k"] == 1)
            for rr in (r, z)
        ]
        np.testing.assert_allclose([a, b], [-2677, -652], atol=1)
        assert rivals(K, T, P)[2][1] < rivals(K, T, P)[3][0]
    for j, m in enumerate(d[f"shift{n}"]):
        p = [*P[:2], m]
        scale = scales(K, T, p)[0][5]
        b, c, *_ = curvature(K, T, p)
        print(
            "Variant",
            j,
            "scale, equivalent dv, cost",
            np.round([scale, b[-1] * DV, c], 4),
        )
        if j >= 8:
            assert abs(scale * [0.8, 1.2][j - 8] - scales(K, T, P)[0][5]) < 0.005
        if n == 35:
            assert abs(b[-1] * DV + 30) < 0.3
    mean, sd, delta, error, use = velocities(n, d[f"keck{n}"])
    assert abs(delta[-1, 0] - [-0.108, -0.129][ix]) < 0.002
    assert np.all(abs(delta[use, 0]) < 2 * error[use])
    check_ground(d, n, K, T)


def main():
    import sys

    assert (
        sha256((HERE / "evidence.npz").read_bytes()).hexdigest()
        == "53242bcea182c96519705d02f5560bee814731b2965e598bdc7bae6a7128c1f6"
    )
    assert (
        sha256((HERE / "timings.csv").read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        == "5996d834ec245641bbc65922c5ecfea33f020196b296d48b6957889a401765d7"
    )
    d = load()
    for n in [34, 35]:
        checks(d, n)
        if "--integrate" in sys.argv:
            for a, (m, rel) in zip(
                d[f"motion{n}"], [(0.0, False), (0.0, True), (1.0, True)]
            ):
                b = predictions(n, m, rel)
                print(
                    "Reintegrated",
                    n,
                    m,
                    rel,
                    "max difference in seconds",
                    np.max(abs(a - b)),
                )
                assert np.max(abs(a - b)) < 0.3
    print(
        "PASS · both interval tests survive. No independent detection of the common acceleration."
    )


if __name__ == "__main__":
    main()
