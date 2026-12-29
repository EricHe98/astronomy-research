"""Re-extract the crest coordinates and test the locked forecasts, offline."""

import csv
import hashlib
import io
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize, nnls

from obtain import catalog
from reduce import GROUND, INJECT, KS, WEDGE
from ridge import bend, local, peaks, recovery, spine
from stis import BAR, r, z

DIST = 1000 / 102.9432
KMS = 4.74047 * DIST
FLOOR = 0.07
WT = np.array([2010.60, 2011.54, 2017.80, 2019.824, 2020.778, 2021.789])
BT = np.array([2018.568, 2020.597, 2022.55])
GT = np.array([2017.764, 2018.502, 2019.682, 2021.673, 2021.696, 2023.595, 2024.448])
GTEST = np.array([1.336, 1.42, 1.54, 1.75, 1.759, 1.964, 2.056])

years = np.array(
    [2010.60, 2011.54, 2014.62, 2015.38, 2015.78, 2016.46, 2017.38, 2017.77]
)
positions = np.array(
    [
        [np.nan, 1.268],
        [0.747, 1.39],
        [1.017, 1.697],
        [1.094, 1.758],
        [1.105, 1.772],
        [1.219, 1.891],
        [1.335, 1.889],
        [1.36, 1.925],
    ]
)


def old(t):
    return np.column_stack(
        [
            np.polyval(np.polyfit(years[1:] - 2017.77, p[1:], 1), t - 2017.77)
            for p in positions.T
        ]
    )


def table(a, deep):
    o = io.StringIO()
    w = csv.writer(o, lineterminator="\n")
    w.writerow(
        [
            "image",
            "side",
            "measure",
            "separation_arcsec",
            "height_mas",
            "prominence_mas",
        ]
    )
    for label, image in [
        *zip(["W" + str(y) for y in WEDGE], a["wedge"]),
        *[(f"B{y}", a[f"bar{y}"]) for y in BAR],
        *[(f"H{y}", a[f"vlt{y}"]) for y in GROUND],
        *[(y, a[y]) for y in KS],
        *[(f"FullH{y}", deep[f"deep{y}"][0]) for y in (2023, 2024)],
    ]:
        h = spine(image)
        for sign, v in zip(["SE", "NW"], [h, h[::-1]]):
            for measure, points in [
                ("crest", [(p, b * 1000, c * 1000) for p, b, c in peaks(v)]),
                ("bend", [(p, b, None) for p, b in local(v)]),
            ]:
                for p, b, c in points:
                    w.writerow(
                        [
                            label,
                            sign,
                            measure,
                            f"{p:.3f}",
                            f"{b:.1f}",
                            f"{c:.1f}" if c else "",
                        ]
                    )
                if not len(points):
                    w.writerow([label, sign, measure, "", "", ""])
    return o.getvalue()


def tracks(a):
    # Only assign after fitting the full trace. All alternatives remain in the table.
    w = np.array([peaks(spine(im))[-2:, 0] for im in a["wedge"][2:]])
    b = [peaks(spine(a[f"bar{y}"]))[:, 0] for y in BAR]
    assert list(map(len, b)) == [1, 2, 2]
    return w, np.array([[b[0][0], np.nan], b[1], b[2]])


def linear(t, x, floor=FLOOR):
    m = np.column_stack([np.ones_like(t), t - 2017.80])
    cov = np.linalg.inv(m.T @ m)
    co = cov @ m.T @ x
    return co, np.sqrt(cov[1, 1]) * floor, np.sum(((m @ co - x) / floor) ** 2)


def circular(t, x, mass):
    # Projection on any fixed sky axis of any circular Kepler orbit.
    def res(p):
        radius, f, phase = p
        a = 2 * np.pi * np.sqrt(mass / radius**3) * (t - t.mean())
        return (radius * f * np.cos(a + phase) / DIST - x) / FLOOR

    fits = [
        least_squares(
            res, [rho, 0.95, -0.65], bounds=([5.0, 0, -np.pi], [300.0, 1.0, np.pi])
        )
        for rho in [10.0, 16.0, 25.0, 50.0]
    ]
    best = min(fits, key=lambda f: f.cost)
    assert best.success
    return 2 * best.cost, best.x


def annual(a, j=0):
    w, b = tracks(a)
    # Combine the two nearby 2020 data sets as one season with no precision bonus.
    return np.array([WT[2], BT[0], WT[3], (BT[1] + WT[4]) / 2, WT[5], BT[2]]), np.array(
        [w[0, j], b[0, j], w[1, j], (b[1, j] + w[2, j]) / 2, w[3, j], b[2, j]]
    )


def bend_motion(a):
    """Tilt-insensitive cross-check. Use the largest positive bend over the full search."""
    images = [
        a["wedge"][2],
        a["bar2018"],
        a["wedge"][3],
        a["bar2020"],
        a["wedge"][4],
        a["wedge"][5],
        a["bar2022"],
    ]
    bends = []
    for im in images:
        q = local(spine(im))
        bends.append(q[q[:, 1].argmax()])
    pos, h = np.array(bends).T
    t, x = annual(a)
    annual_bend = np.r_[pos[:3], np.mean(pos[3:5]), pos[5:]]
    speed = linear(t, annual_bend)[0][1] * KMS
    print("Strongest optical bends, arcsec and mas", pos, h, "km/s", speed)
    radius, projection, _ = circular(t, x, 0.6)[1]
    nw = max(np.max(local(h[::-1])[:, 1], initial=0) for h in a["roll2022"])
    np.testing.assert_allclose(
        [h[0], h[-1], speed, nw, radius, projection],
        [44.924, 44.563, 4.533, 10.053, 27.019, 1],
        atol=0.005,
    )
    np.testing.assert_allclose(
        pos, [1.350, 1.450, 1.525, 1.625, 1.650, 1.750, 1.825], atol=0.001
    )


def travel(t, x, mass):
    """Most generous projected motion consistent with negative orbital energy.

    If s is projected separation along one axis and R >= s is true distance,
    |ds/dt| <= sqrt(2GM/R) <= sqrt(2GM/s). Therefore s**1.5 is Lipschitz.
    Fitting this envelope only gives a lower bound on the cost of a bound orbit.
    """
    u = (x * DIST) ** 1.5
    minimum = ((u[-1] - u[0]) / (t[-1] - t[0])) ** 2 / (18 * np.pi**2)
    dt = 1.5 * np.sqrt(8 * np.pi**2 * mass) * np.diff(t)

    def cost(v):
        return np.sum(((v ** (2 / 3) / DIST - x) / FLOOR) ** 2)

    opt = minimize(
        cost,
        u,
        method="SLSQP",
        constraints={"type": "ineq", "fun": lambda v: dt - abs(np.diff(v))},
        bounds=[(1, None)] * len(t),
        options={"ftol": 1e-9},
    )
    assert opt.success and np.all(abs(np.diff(opt.x)) <= dt + 1e-6)
    return minimum, opt.fun


def shapes(a):
    """Retrospective test of stationary features which change their relative height."""
    early, late = spine(a["wedge"][2]), spine(a["bar2022"])

    # Use the early astrometry only to shift the 2017 shape. Give the static
    # rival both endpoint profiles and refit both amplitudes independently.
    def score(t, image, lo=1, hi=2.1, reverse=False):
        grid = r[(r >= lo - 1e-6) & (r <= hi + 1e-6)]
        y = spine(image)
        if reverse:
            y = y[::-1]
        h = np.interp(grid, r, y)
        move = old(np.array([t]))[0, 0] - 1.360
        X = np.c_[
            np.interp(grid, r, early),
            np.interp(grid, r, late),
            np.interp(grid - move, r, early),
        ]
        good = np.isfinite(np.c_[h, X]).all(axis=1)
        B = np.c_[np.ones(len(grid)), grid][good]
        assert len(B) >= 20
        Q = np.eye(len(B)) - B @ np.linalg.pinv(B)
        residual = [
            nnls(Q @ model[good], Q @ h[good])[1] for model in (X[:, :2], X[:, 2:])
        ]
        return 1000 * np.array(residual) / np.sqrt(len(B))

    data = [
        (BT[0], a["bar2018"]),
        (WT[3], a["wedge"][3]),
        (BT[1], a["bar2020"]),
        (WT[4], a["wedge"][4]),
        (WT[5], a["wedge"][5]),
    ]
    data += [(t, a[f"vlt{y}"]) for t, y in zip(GT[1:], GROUND[1:], strict=True)]
    return np.array(
        [
            [score(t, im, *args) for t, im in data]
            for args in [(), (0.9, 2.2), (1.15, 2), (1, 2.1, True)]
        ]
    )


def footprint(a):
    """Does the new DQ footprint alone move or remove a 2022 crest?"""
    from scipy.ndimage import map_coordinates

    from stis import U, median

    visits = a["bar_visits"].astype(float)
    keep = a["bar_support"].astype(bool)
    matched = median(np.where(keep, visits, np.nan))
    assert len(peaks(spine(matched))) == 1
    np.testing.assert_allclose(peaks(spine(matched))[0, 0], 1.9123, atol=0.0001)
    cover = [
        np.isfinite(matched[abs(z) < 0.25][:, abs(r - rho) < 0.2]).mean()
        for rho in (1.84, 3.17)
    ]
    # Apply the actual four SE masks after putting the same test warp into
    # the NW light in each visit. This isolates support loss after subtraction.
    warped = []
    for height in (0.035, 0.070):
        for target in np.linspace(1.25, 2.35, 45):
            u = np.clip((U - target) / np.where(U < target, 0.33, 0.43), -1, 1)
            grid = np.indices(U.shape, dtype=float)
            grid[0] -= height * np.cos(np.pi * u / 2) ** 2 / 0.025
            added = np.array(
                [
                    map_coordinates(v[:, ::-1], grid, order=1, cval=np.nan)
                    for v in visits
                ]
            )
            err = []
            for stack in (added, np.where(keep, added, np.nan)):
                p = peaks(spine(median(stack)))[:, 0]
                err.append(min(p - target, key=abs, default=np.inf))
            warped.append([height, target, *err])
    return np.array(cover), np.array(warped)


def ks_check(image):
    """Apply both registered K-band criteria at the optical endpoint."""
    x = 1.84
    h = spine(image)
    f = bend(h) * 1000
    q = peaks(h)[:, 0]
    near = q[np.abs(q - x) < 0.15]
    lobes = local(h)
    lobes = lobes[np.abs(lobes[:, 0] - x) < 0.15]
    support = any(
        b > max(20.0, np.interp(-p, r, f), np.interp(1.36, r, f)) for p, b in lobes
    )
    return bool(len(near) and support), near, lobes, np.interp([x, 1.36, -x], r, f)


def audit(a):
    print("au/arcsec", DIST)
    print(
        "early",
        [(y, peaks(spine(d))[:, 0].round(4)) for y, d in zip(WEDGE, a["wedge"])],
    )
    w, b = tracks(a)
    print("BAR5", b)
    print(
        "WEDGE-based H predictions",
        np.polyval(np.polyfit(WT[2:] - 2017.8, w[:, 0], 1), GT - 2017.8),
    )
    print(
        "WEDGE-based BAR5 predictions",
        np.polyval(np.polyfit(WT[2:] - 2017.8, w[:, 0], 1), BT - 2017.8),
    )
    print(
        "Early apparent speeds",
        np.polyfit(years[1:] - 2017.77, positions[1:], 1)[0] * KMS,
    )
    print("WEDGE residuals", w[1:] - old(WT[3:]))
    print(
        "WEDGE forecast costs",
        np.sum(((w[1:] - old(WT[3:])) / FLOOR) ** 2, axis=0),
        np.sum(((w[1:] - positions[-1]) / FLOOR) ** 2, axis=0),
    )
    print("displacement scores", (w[-1] - w[0]) / (2**0.5 * FLOOR))
    for j in range(2):
        t, x = annual(a, j)
        good = np.isfinite(x)
        t, x = t[good], x[good]
        for tt, xx in [(WT[2:], w[:, j]), (t, x)]:
            p, s, c = linear(tt, xx)
            print(
                "track",
                j,
                len(tt),
                "fit",
                p,
                s,
                "speed",
                p[1] * KMS,
                s * KMS,
                "cost",
                c,
                "stationary",
                np.sum(((xx - xx.mean()) / FLOOR) ** 2),
            )
        print(
            "circular",
            [(mass, round(circular(t, x, mass)[0], 2)) for mass in [0.5, 0.6, 0.7]],
        )
        print(
            "deletions",
            np.round(
                [
                    linear(np.delete(t, i), np.delete(x, i))[0][1] * KMS
                    for i in range(len(t))
                ],
                3,
            ),
        )
        print(
            "end radius",
            x[-1] * DIST,
            "escape",
            [
                np.sqrt(2 * 4 * np.pi**2 * m / (x[-1] * DIST)) * 4.74047
                for m in [0.5, 0.6, 0.7]
            ],
        )
    print(
        "endpoint displacement au",
        (b[-1, 0] - w[0, 0]) * DIST,
        "allowance",
        np.sqrt(2) * FLOOR * DIST,
    )
    print("sparse Sep 11", local(spine(a["sparse"])))
    print("WEDGE variants")
    for y, im, c in zip(WEDGE, a["wedge"], a["checks"]):
        print(y, [peaks(h)[:, 0].round(3).tolist() for h in [*c, spine(im, 1)]])
    for y in BAR:
        print(
            "BAR",
            y,
            [
                (
                    peaks(h)[:, 0].round(3).tolist(),
                    local(h).round(2).tolist(),
                    local(h[::-1]).round(2).tolist(),
                )
                for h in a[f"roll{y}"]
            ],
        )
    for y, x in zip(GROUND, GTEST):
        h = spine(a[f"vlt{y}"])
        c = a[f"core{y}"]
        print(
            "H central mask",
            y,
            peaks(c)[:, 0].round(4),
            np.round(np.interp([x, 1.36, -x], r, bend(c)) * 1000, 2),
        )
        print(
            "H",
            y,
            peaks(h)[:, 0].round(3),
            "bend SE/NW",
            local(h).round(2).tolist(),
            local(h[::-1]).round(2).tolist(),
        )
        print(
            "moving,static,NW",
            np.round(np.interp([x, 1.36, -x], r, bend(h)) * 1000, 2),
            "split bends at prediction",
            np.round([np.interp(x, r, bend(f)) * 1000 for f in a[f"split{y}"]], 2),
            "split maxima",
            [
                (q[q[:, 1].argmax()].round(2).tolist() if len(q) else [])
                for q in map(local, a[f"split{y}"])
            ],
        )
        if y in INJECT:
            for case in ["compact", "diffuse"]:
                f = spine(a[case + str(y)])
                print(
                    case, local(f).round(2).tolist(), local(f[::-1]).round(2).tolist()
                )

    for k in KS:
        for side in [a[k], a[k][:, ::-1]]:
            zone = (r > 1.2) & (r < 2.7)
            print(
                k,
                "disk span",
                np.isfinite(spine(side)[zone]).sum(),
                "on/off",
                np.median(side[abs(z) < 0.075][:, zone]),
                np.median(side[abs(z) > 0.33][:, zone]),
            )
        print(
            k,
            ks_check(a[k]),
            "split bends at 1.84",
            np.round([np.interp(1.84, r, bend(h)) * 1000 for h in a["split" + k]], 2),
        )


def stress(a):
    c, w = footprint(a)
    np.testing.assert_allclose(c, [0.78125, 0.66875], atol=0.00001)
    print("Strict support near the two crests", c)
    for h, count in [(0.035, [13, 21]), (0.070, [45, 45])]:
        q = w[w[:, 0] == h]
        observed = (abs(q[:, 2:]) < 0.15).sum(0)
        np.testing.assert_array_equal(observed, count)
        print(
            "Warp height, nominal and support-matched recoveries out of 45", h, observed
        )
    ref = np.array([1.36, 1.55, 1.65, 1.75, 1.42, 1.63, 1.85])
    clean = np.array(
        [
            min(peaks(z0)[:, 0], key=lambda x: abs(x - q))
            for z0, q in zip(a["clean"], ref, strict=True)
        ]
    )
    assert len(peaks(a["clean"][-1])) == 1
    u = clean[[0, 4, 1, 2, 3, 6]]
    u[3] = (clean[2] + clean[5]) / 2
    speed = linear(annual(a)[0], u)[0][1] * KMS
    np.testing.assert_allclose(
        [(u[-1] - u[0]) * DIST, speed], [5.411, 5.111], atol=0.001
    )
    print("Zero DQ, seasonal radii and speed", u, speed)
    loss = shapes(a)
    print(
        "Profile RMS, stationary mix vs translated early arch, mas",
        np.round(loss[0], 2),
    )
    assert (loss[:3, :7, 1] < loss[:3, :7, 0]).all()
    assert (loss[3, :5, 1] > loss[3, :5, 0]).all()
    np.testing.assert_allclose(
        loss[0, [1, 6, 9, 10]],
        [[23.50, 4.15], [40.11, 5.88], [3.05, 3.35], [3.37, 3.39]],
        atol=0.006,
    )
    for j in [0, 1]:
        t, x = annual(a, j)
        g = np.isfinite(x)
        costs = np.array([travel(t[g], x[g], mass) for mass in (0.5, 0.6, 0.7)])
        np.testing.assert_allclose(costs[:, 0], [0.195, 1.247][j], atol=0.001)
        np.testing.assert_allclose(
            costs[:, 1], [[0, 0, 0], [14.67, 10.18, 6.79]][j], atol=0.006
        )
        print(
            "Travel, minimum mass at exact endpoints and minimum envelope costs", costs
        )


def verify(a):
    bend_motion(a)
    stress(a)
    w, b = tracks(a)
    np.testing.assert_allclose(
        w, [[1.347, 2.217], [1.538, 2.609], [1.675, 2.807], [1.769, 2.994]], atol=0.001
    )
    np.testing.assert_allclose(b[:, 0], [1.4515, 1.6549, 1.8354], atol=0.001)
    np.testing.assert_allclose(peaks(spine(a["wedge"][0]))[:, 0], [1.273], atol=0.001)
    np.testing.assert_allclose(
        peaks(spine(a["wedge"][1]))[:, 0], [0.677, 1.358], atol=0.001
    )
    for primary, im, variants in zip(w[:, 0], a["wedge"][2:], a["checks"][2:]):
        for trace in [*variants, spine(im, 1)]:
            assert np.min(abs(peaks(trace)[:, 0] - primary)) <= 0.02
    assert abs(w[0, 1] - 1.925) > 0.15 and abs(w[0, 0] - 1.36) < 0.15
    assert (w[-1, 0] - w[0, 0]) / (np.sqrt(2) * FLOOR) > 4
    np.testing.assert_allclose(old(WT[3:])[:, 0], [1.551, 1.646, 1.747], atol=0.001)
    for y, p in zip(BAR, [1.42, 1.63, 1.85]):
        for h in a[f"roll{y}"]:
            q = local(h)
            q = q[abs(q[:, 0] - p) < 0.15]
            assert len(q) > 0 and q[:, 1].max() > 20
            assert np.max(local(h[::-1])[:, 1], initial=0) < 20
    for y, target in [(2017, 1.36), (2018, 1.439), (2019, 1.528)]:
        assert np.min(abs(peaks(spine(a[f"vlt{y}"]))[:, 0] - target)) < 0.003
    for y in (2023, 2024):
        assert not np.any(abs(peaks(spine(a[f"vlt{y}"]))[:, 0] - INJECT[y]) < 0.2)
        for case in ["compact", "diffuse"]:
            q = local(spine(a[case + str(y)]))
            row = q[q[:, 1].argmax()]
            assert abs(row[0] - INJECT[y]) < 0.06 and row[1] > 20
    for y in (2023, 2024):
        assert not np.any(abs(peaks(a[f"core{y}"])[:, 0] - INJECT[y]) < 0.2)
    for y, target in [(2017, 1.333), (2018, 1.430), (2019, 1.488), (2021, 1.717)]:
        assert np.min(abs(peaks(a[f"core{y}"])[:, 0] - target)) < 0.002
    for j, expected in enumerate([4.722, 9.149]):
        t, x = annual(a, j)
        g = np.isfinite(x)
        p, s, cost = linear(t[g], x[g])
        np.testing.assert_allclose(
            [s * KMS, cost, np.sum(((x[g] - x[g].mean()) / FLOOR) ** 2)],
            [[0.7853, 0.2553, 36.4068], [0.8727, 0.05794, 109.9458]][j],
            atol=0.0002,
        )
        assert abs(p[1] * KMS - expected) < 0.002
        assert abs(circular(t[g], x[g], 0.6)[0] - [2.195, 53.335][j]) < 0.02
    assert abs((b[-1, 0] - w[0, 0]) * DIST - 4.7475) < 0.001
    assert np.allclose(
        np.sum(((w[1:] - old(WT[3:])) / FLOOR) ** 2, axis=0),
        [0.309, 217.037],
        atol=0.005,
    )
    assert np.allclose(
        np.sum(((w[1:] - positions[-1]) / FLOOR) ** 2, axis=0),
        [60.928, 487.519],
        atol=0.005,
    )
    for year, pos, level in [
        (2018, 1.45, 48.74),
        (2019, 1.525, 84.76),
        (20210903, 1.65, 17.94),
        (2021, 1.725, 31.10),
    ]:
        q = local(spine(a[f"vlt{year}"]))
        np.testing.assert_allclose(q[q[:, 1].argmax()], [pos, level], atol=0.011)
    rows = catalog()
    assert len(rows) == 505 and len({r["product"] for r in rows}) == 505
    krows = [row for row in rows if row["group"] in KS]
    assert len(krows) == 48 and sum(int(row["n_integrations"]) for row in krows) == 528
    assert [ks_check(a[k])[0] for k in KS] == [False, True, False]
    np.testing.assert_allclose(
        [ks_check(a[k])[-1][0] for k in KS], [14.37, 26.40, -4.48], atol=0.01
    )
    assert [row["product"] for row in rows if row["status"] != "used"] == [
        "SPHER.2023-08-06T04:00:51.131"
    ]
    assert (
        sum(
            int(row["n_integrations"])
            for row in rows
            if row["instrument"] == "IRDIS"
            and row["status"] == "used"
            and row["group"] not in KS
        )
        == 2209
    )
    ground = [
        r
        for r in rows
        if r["instrument"] == "IRDIS" and r["status"] == "used" and r["group"] not in KS
    ]
    assert len(ground) == 309 and sum(float(r["seconds"]) for r in ground) == 4688
    assert sum(float(r["seconds"]) * int(r["n_integrations"]) for r in ground) == 31248
    for y, expected in zip(GROUND, [65.07, 46.06, 83.05, 8.34, 27.80, 5.04, 0.21]):
        x = GTEST[GROUND.index(y)]
        actual = np.interp(x, r, bend(spine(a[f"vlt{y}"]))) * 1000
        assert abs(actual - expected) < 0.01
    null, checks = recovery(a["wedge"][:3])
    print(
        "recovery",
        [
            (
                int(((abs(checks[:, 4]) < 0.15) & (checks[:, 2] == h)).sum()),
                int(checks[checks[:, 2] == h, 5].sum()),
            )
            for h in [0.045, 0.085]
        ],
    )
    assert [len(p) for j, s, p in null] == [0, 1, 0, 1, 0, 1]
    for height, count in [(0.045, 88), (0.085, 120)]:
        trials = checks[checks[:, 2] == height]
        assert len(trials) == 120 and trials[:, 5].sum() == 10
        assert np.sum(abs(trials[:, 4]) < 0.15) == count


def verify_depth(a):
    """This is a retrospective reduction of two existing nights, not a new reserve."""
    rows = [
        q
        for q in catalog()
        if q["instrument"] == "IRDIS" and q["group"] in ("2023", "2024")
    ]
    assert len(rows) == len(set(a["full_sha256"])) == 64
    np.testing.assert_array_equal(a["cube_ids"], [q["product"] for q in rows])
    assert all(len(h) == 64 and int(h, 16) > 0 for h in a["full_sha256"])
    assert sum(float(q["seconds"]) * 11 for q in rows) == 11264
    for year, expected, delta, channels in [
        (
            2023,
            [6.02, 0.80, -1.20, 6.48],
            [[69.93, 47.08], [26.61, 11.11]],
            [5.18, 7.05, -2.59, 7.85, 29.46],
        ),
        (
            2024,
            [-0.74, -5.98, -1.09, -0.70],
            [[61.72, 37.71], [19.25, 9.99]],
            [-0.49, -0.87, -0.40, 0.31, -1.87],
        ),
    ]:
        x = INJECT[year]

        def summary(h, x=x):
            return np.interp([x, 1.36, -x], r, bend(h)) * 1000

        def near(h, x=x):
            absolute = peaks(h)[:, 0]
            return absolute[abs(absolute - x) < 0.20]

        base, compact, diffuse = map(spine, a[f"deep{year}"])
        rest = spine(a[f"rest{year}"])
        values = summary(base)
        np.testing.assert_allclose([*values, summary(rest)[0]], expected, atol=0.02)
        assert not len(near(base)) and not len(near(rest))
        assert not len(near(base[::-1]))
        print(
            year,
            "all planes: forecast/stall/NW (mas)",
            values.round(2),
            "without index 1",
            round(summary(rest)[0], 2),
        )
        for side in (base, base[::-1]):
            crests = local(side)
            print("SE" if side is base else "NW", "local maxima", crests.round(3))
            assert np.all(crests[:, 1] < 20)
        for name, h, target in zip(
            ["compact", "diffuse"], [compact, diffuse], delta, strict=True
        ):
            change = (summary(h) - values)[[0, 2]]
            np.testing.assert_allclose(change, target, atol=0.02)
            offsets = [near(side) - x for side in (h, h[::-1])]
            if name == "compact":
                assert all(len(u) == 1 and abs(u[0]) < 0.04 for u in offsets)
            else:
                assert [len(u) for u in offsets] == [int(year == 2023), 0]
            print(
                name,
                "SE/NW increments (mas)",
                change.round(2),
                "crest offsets (arcsec)",
                [u.round(3).tolist() for u in offsets],
                "injected local maxima",
                local(h).round(3),
                local(h[::-1]).round(3),
            )
        for label, n in [("dit", 11), ("thirds", 5)]:
            traces = a[label + str(year)]
            assert traces.shape == (n, len(r))
            heights = np.array([summary(h)[0] for h in traces])
            found = [i for i, h in enumerate(traces) if len(near(h))]
            assert found == ([4] if year == 2023 and label == "thirds" else [])
            print(year, label, "bends", heights.round(2), "nearby crest indices", found)
            if label == "thirds":
                np.testing.assert_allclose(heights, channels, atol=0.02)
                if found:
                    print(
                        "Last third SE and NW local maxima",
                        local(traces[-1]),
                        local(traces[-1, ::-1]),
                    )
                    assert np.max(local(traces[-1, ::-1])[:, 1]) > np.max(
                        local(traces[-1])[:, 1]
                    )


DIGESTS = {
    "late.npz": "bd096aa9121fb833a796cd5c1d3ec22c62a0556f75e93792d8167e3f763bdf33",
    "strips.npz": "9f638bfa01792903c183228492854a49b3c3bf2037fb477be9682c6d14703698",
    "archive.csv": "c857d32e29934cf7bc26941a87ff4f313068a9e60a4a4d59b94ed92611f6cdfa",
}
if __name__ == "__main__":
    for filename, expected in DIGESTS.items():
        data = Path(filename).read_bytes()
        if filename.endswith(".csv"):
            data = data.replace(b"\r\n", b"\n")
        assert hashlib.sha256(data).hexdigest() == expected, filename
    a = np.load("strips.npz")
    if "--audit" in sys.argv:
        audit(a)
    verify(a)
    deep = np.load("late.npz")
    verify_depth(deep)
    if "--write" in sys.argv:
        Path("peaks.csv").write_text(table(a, deep), encoding="utf8", newline="")
    else:
        assert Path("peaks.csv").read_text() == table(a, deep)
    print("PASS • Hubble, VLT, controls and failed forecasts")
