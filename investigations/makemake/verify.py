"""Offline replay from registered stacks, not the raw telescope downloads."""

from pathlib import Path
import sys, os
import numpy as np
from astropy.time import Time
from orbit import geometry, search, refine, prediction, torque, drift_fit, AU, MAS
from forecast import sample, future
from detect import positions
from encounters import (
    curves,
    calendar,
    schedule,
    draws,
    event,
    seasons,
    log_test,
    overlap,
    export,
)
from silhouette import gm, simulations, shape, fit, view
from webb import response


def iso(t):
    return Time(t, format="mjd").iso


def hst(data):
    keys, g, xy = sample(data)
    assert len(keys) == 13 and sum(k.startswith("ifmc") for k in keys) == 4
    ref = np.array(
        [
            [-4920, 21155],
            [2763, -18512],
            [-4744, 23117],
            [3962, -13893],
            [3268, -21230],
            [-3752, 18732],
            [-5381, 15738],
            [4748, -13862],
            [-4445, 13639],
        ]
    )
    delta = xy[:9] - ref * [-1, 1] * MAS / (AU * g[:9, 4:5])
    print("Bamberger early differences (mas)", np.linalg.norm(delta, axis=1).round(1))
    assert np.max(np.linalg.norm(delta, axis=1)) < 80
    assert np.linalg.norm(xy[0] - [124, 558]) < 6
    obs = positions(data, verbose=True)
    assert len(obs) == 17
    for k in obs:
        assert abs(np.mean(data[k + "_time"]) - geometry()[k][0]) * 86400 < 0.01
    grid = curves()
    from orbit import basis

    interp = grid(g[:, 1])
    assert np.max(abs(interp[:, 0] - g[:, 0])) * 86400 < 0.01
    assert (
        np.max(np.linalg.norm(interp[:, 1:4] - basis(g[:, 2], g[:, 3])[2], axis=1))
        * 23038
        < 0.01
    )
    for ecc in (False, True):
        fits = search(g[:9], xy[:9], ecc=ecc)
        joint = search(g, xy, ecc=ecc)
        assert fits[1][1] - fits[0][1] < 16
        assert joint[2][1] > 400
        print(
            "eccentric",
            ecc,
            "joint parameters and costs",
            [(r[0].round(6), round(r[1], 3)) for r in joint[:2]],
            "next",
            joint[2][1],
        )
        deleted = []
        for i, (u, c, cov) in enumerate(fits[:2]):
            pred = prediction(u, g[9:])
            err = pred - xy[9:]
            z = future(u, cov, g[9:])
            V = np.cov(z.reshape(len(z), -1).T) + np.eye(8) * 100
            print(
                "early cost, prediction, errors, correlated forecast cost",
                round(c, 2),
                pred.round(1),
                np.linalg.norm(err, axis=1).round(1),
                round(err.ravel() @ np.linalg.solve(V, err.ravel()), 2),
            )
            v, c, C = refine(u, g, xy, 10.0, ecc)
            assert abs(c - joint[i][1]) < 0.01
            if not ecc and not i:
                assert np.max(np.linalg.norm(err, axis=1)) < 9
            deleted.append(
                [
                    refine(v, np.delete(g, j, 0), np.delete(xy, j, 0), 10.0, ecc)[1]
                    for j in range(9, len(keys))
                ]
            )
        gaps = np.subtract(*deleted[::-1])
        print("delete 1 gaps", gaps.round(2))
        assert np.min(gaps) > 60 and joint[1][1] - joint[0][1] > 140
        if not ecc:
            early = fits[:2]
            circular = joint[0]
        else:
            for i, (v, c, C) in enumerate(joint[:2]):
                h = torque(v, g, xy)
                f, free = drift_fit(v, g, xy)
                print(
                    "bounded tilt rate, min cost, free tilt rate, free cost",
                    np.degrees(np.linalg.norm(h[0][0][7:])),
                    min(q[1] for q in h),
                    np.degrees(np.linalg.norm(f[7:])),
                    free,
                )
                if i:
                    assert min(q[1] for q in h) > 100
                else:
                    z = np.stack([event(a, grid) for a, _ in h])
                    print("stress range", z.min(0), z.max(0))
                    assert z[:, 3].min() < 300 and z[:, 3].max() > 930
    v = circular[0]
    stresses(v, grid)
    trial = np.vstack((xy[:9] - delta, xy[9:]))
    u, c, _ = refine(v, g, trial)
    print("using published early coordinates", c, event(u, grid))
    for tag in ("icoh", "idmg", "idx7", "ifmc", "median", "rotate"):
        if tag in ("median", "rotate"):
            alt = positions(data, tag)
            m = [j for j, k in enumerate(keys) if alt[k][0]]
            y = np.stack([alt[keys[j]][1] for j in m])
        else:
            m = [j for j, k in enumerate(keys) if not k.startswith(tag)]
            y = xy[m]
        u, c, C = refine(v, g[m], y)
        print("stress", tag, len(m), round(c, 2), round(event(u, grid)[3], 1))
    return circular, joint[0], early


def webb_test(early):
    results = []
    with np.load("webb.npz") as d:
        for k, g in geometry().items():
            if not k.startswith("jw"):
                continue
            scores = []
            for u, _, _ in early:
                loc = prediction(u, g[None])[0]
                a = np.stack([response(d[k], loc, j) for j in range(3)])
                assert np.isfinite(a).all()
                scores.append(
                    [*np.round(a[:, 0] * 100, 2), 1 + int(sum(a[-1] > a[-1, 0]))]
                )
            results.append(scores)
            print(k, np.array(scores).tolist())
    z = np.array(results)
    assert z.shape == (7, 2, 4) and z[2, 0, -1] == 1 and z[0, 0, 1] < 0
    assert np.all(z[:, 0, 2] > z[:, 1, 2])


def limb(v):
    pa, cos, st = view(v)
    print("Sky PA, orbit cosine, GM", np.degrees(pa), cos, gm(v))
    for p in (0, 22.8266, 11.4133, 7.77):
        print(
            "spin, equatorial radius, conditional error, polar radius, density, cost",
            p,
            shape(v, p).round(4),
        )
    print("free flattening", fit(v, None))
    assert abs(2 * shape(v, 0)[0] - 1430) < 2
    assert 0.9 < shape(v, 11.4133)[-1] - shape(v, 22.8266)[-1] < 1.2
    print("half flattening", shape(v, 11.4133, factor=0.5).round(3))
    for kw in [
        dict(floor=2),
        dict(floor=10),
        dict(duration=True),
        dict(angle=5),
        dict(angle=-5),
        *[dict(drop=i) for i in range(5)],
    ]:
        cost = [fit(v, p, **kw)[2] for p in (0, 22.8266, 11.4133, 7.77)]
        print(kw, np.round(cost, 2))
        assert abs(cost[1] - cost[2]) < 3.0
    sim = simulations(v)
    print("simulated median gap, correct winner, gap >=9", sim)
    assert not sim[:, 2].any()


def stresses(v, grid):
    w = schedule(v, grid)
    for r in (755, 800, 845):
        print("radii sum, counts and edges", r, seasons(v, grid, r))
    for lo, hi in ((58119, 58484), (59945, 61771)):
        print(
            "minimum separations", lo, w[(w[:, 1] >= lo) & (w[:, 1] < hi), 2::2].min(0)
        )
    mid = event(v, grid)[3]
    print("40/85/130 km moon signal scale", overlap(mid, np.array([40, 85, 130])))
    with np.load("occult.npz") as geo:
        g = geo["observer"][1]
        x = prediction(v, g[None])[0] * g[-1] * AU / MAS
        center = fit(v, 0)[0][:2] + x
        speed = geo["vel"]
        print(
            "2011 satellite offset, closest shadow (km)",
            x,
            np.linalg.norm(center - speed * (center @ speed / (speed @ speed))),
        )


def dates(fit, write=False):
    v, c, C = fit
    grid = curves()
    w = schedule(v, grid)
    print("event", event(v, grid), iso(event(v, grid)[[0, 2, 4]]))
    print("season [count, first, last]", seasons(v, grid))
    assert len(w) > 1000
    a, b, d, h, j = log_test(w)
    print("log counts", len(a), len(set(a)), sum(b > 0), a[h], a[j])
    assert (
        len(a) == 76
        and b[j].tolist() == [8.0]
        and a[j].tolist() == [57079.95]
        and not h.any()
    )
    print(
        "near-side speed, duration, depth",
        2 * np.pi * v[0] / (v[1] * 24),
        2 * np.sqrt(800**2 - event(v, grid)[3] ** 2) / (2 * np.pi * v[0] / (v[1] * 24)),
        overlap(event(v, grid)[3]),
    )
    pars, z = draws(v, C, grid)
    print(
        "mass 1e21 kg",
        np.percentile([gm(x) / 6.67430e-11 / 1e12 for x in pars], [16, 50, 84]),
    )
    print("events marginal 95%", np.percentile(z, [2.5, 50, 97.5], 0).round(3))
    print(
        "limb sensitivity, impact fractions",
        [(r, np.sum(z[:, 1:4:2] < r, axis=0).tolist()) for r in (755, 800, 845)],
    )
    print(
        "orbit spread in 11 h solution",
        np.round(
            np.percentile(
                [shape(p, 11.4133)[[0, 2, 3]] for p in pars[:128]], [2.5, 97.5], axis=0
            ),
            4,
        ),
    )
    q = calendar(pars, grid)
    print(
        "2018 geometrical hits to Nov",
        np.sum(q[:, q[0, :, 1] > 58119, 2:5:2].min(axis=1) < 800, axis=0),
    )
    for i in (1, 3):
        out = np.array(
            [[u[0], u[-1], len(u)] for s in q for u in [s[s[:, i + 1] < 800, i]]]
        )
        print(
            "first,last,count", i, np.percentile(out, [2.5, 50, 97.5], axis=0).round(2)
        )
    assert 610 < event(v, grid)[3] < 635 and 830 < event(v, grid)[1] < 850
    if write:
        export(v, pars, grid, write)


def main():
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument(
        "--calendar", help="optional local CSV of eccentric-fit conjunctions"
    )
    p.add_argument("--calibrate", action="store_true")
    args = p.parse_args()
    os.chdir(Path(__file__).resolve().parent)
    data = dict(np.load("hst.npz"))
    circ, ecc, early = hst(data)
    webb_test(early)
    limb(circ[0])
    dates(circ)
    dates(ecc, args.calendar)
    if args.calibrate:
        from calibrate import trial, summary

        q = trial(data, verbose=False)
        summary(q)
        stats = np.vstack([a[0] for a in q.values()])[:, 1].reshape(-1, 3).sum(0)
        assert sum(a[1] for a in q.values()) == 0
        np.testing.assert_allclose(stats, [0, 80, 199], atol=1, rtol=0)
    print("OK: Hubble forecasts, Webb contrasts, silhouette and conjunction search")


if __name__ == "__main__":
    main()
