"""Re-extract the crest coordinates and test the locked forecasts, offline."""

import csv
import hashlib
import io
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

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


def table(a):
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


def verify(a):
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


DIGESTS = {
    "strips.npz": "68ef47733928b2f7797543efc4a812d9c911cf52adb9fe5013509d4e950e3f61",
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
    if "--write" in sys.argv:
        Path("peaks.csv").write_text(table(a), encoding="utf8", newline="")
    else:
        assert Path("peaks.csv").read_text() == table(a)
    print("PASS • Hubble, VLT, controls and failed forecasts")
