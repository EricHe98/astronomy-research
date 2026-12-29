"""Offline test, adjudication and data behind shells.png (Python 3.12)."""

import argparse
import csv
import io
from pathlib import Path

import numpy as np

from archive import DAY0, HST, NOVA
from hubble import SCALE, fit, groups, growth, project, weights
from model import RADII, calibrate, compare, points, rings
from radio import compare_radio
from scans import panel
from sensitivity import (
    alternatives,
    aperture_edge,
    response_match,
    fixed_layers,
    matched,
    powerlaw,
    repeat_pairs,
    response_check,
    sample,
    shifted,
    vary,
)
from spectra import report_stis


def objects(z, k):
    a = z[k + "ref"]
    return panel(k, z[k + "nova"], a), panel(k, a, a)


def coverage(d):
    return d["valid"] & (d["age"] > 0) & (d["cl"] != 3)


def ledger(z):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(
        [
            "field",
            "transit",
            "mjd",
            "pa_deg",
            "class",
            "n_ccd",
            "reject",
            "age_ratio",
            "primary",
            "point_error",
            "ring_mas",
            "scale502",
            "scale657",
            "low",
            "high",
            "shape_weight502",
        ]
    )
    for k in NOVA:
        d, _ = objects(z, k)
        u = coverage(d)
        data = np.full((len(u), 7), np.nan)
        v = d["valid"]
        data[v, 0] = np.sqrt(points(d["v"][v], d["lsf"][v]))
        data[v, 1] = RADII[rings(d, v)[0].argmin(1)]
        choices = []
        for j, b in enumerate((502, 657)):
            h = z[k + str(b)]
            q, f, _ = fit(d, u, h)
            ix = q.argmin(1)
            data[u, j + 2] = SCALE[ix]
            choices.append(SCALE[ix])
            if j == 0:
                data[u, -1] = f[np.arange(len(ix)), ix]
            for s in (-20, 20):
                p = d["lsf"].copy()
                p[u] = shifted(d, u, s)
                choices.append(SCALE[fit(dict(d, lsf=p), u, h)[0].argmin(1)])
        data[u, 4:6] = np.column_stack([np.min(choices, 0), np.max(choices, 0)])
        for i, tid in enumerate(z[k + "novatid"]):
            row = [d[x][i] for x in ("day", "pa", "cl", "n", "reason", "age", "main")]
            writer.writerow(
                [
                    k,
                    tid,
                    *[
                        format(v, ".8f") if np.isfinite(v) else ""
                        for v in [*row, *data[i]]
                    ],
                ]
            )
    return buf.getvalue()


def audit_band(d, ctrl, z, k, b):
    m, _day, t, w = sample(d)
    stack = z[k + str(b)]
    h = project(d, m, stack)
    other = project(d, m, z[k + ("657" if b == 502 else "502")])
    trials = matched(d, ctrl, h, other)
    assert trials[:, 0].max() < 0 < trials[:, 1].min()
    vary(d, stack)
    g = [growth(fit(d, m, stack[[0, j]])[0], t, w)[-1] for j in range(1, len(stack))]
    print("one WFC3 star at a time", np.round(g, 5))
    assert sum(np.array(g) > 0) >= len(g) - 1
    u = coverage(d)
    late = u & (d["age"] > 1.5)
    pair = fixed_layers(d, h)
    ext = project(d, u, stack)
    delay = fixed_layers(d, ext[late[u]], late, pair[:2])
    total = fixed_layers(d, ext, u)
    assert (
        delay[2]
        > growth(fit(d, late, stack)[0], d["age"][late], weights(d["day"][late]))[3]
    )
    print(
        "primary / later at locked radii / pooled re-fit",
        np.round([pair[-1], delay[-1], total[-1]], 5),
    )


def instrument_sensitivity(z, k, d, ctrl):
    """Retrospective. Neither color nor cropping selects the main visits."""
    m, day, age, w = sample(d)
    colors = z[k + "color"]
    assert np.sum(age < 1) == (2 if k == "sgr" else 23)
    assert len(z[k + "blueids"]) == 8
    assert not set(z[k + "ids"]) & set(z[k + "blueids"])
    assert len(z[k + "blue"]) == len(set(z[k + "bluetid"]))
    tests = []
    for tag, extra in [("local", None), ("plus blue", (z[k + "blue"], z[k + "bluebp"]))]:
        changed, summary = response_match(d, ctrl, z[k + "stars"], colors, extra)
        tests.append(changed)
        print(k, tag, "cell stars, same-row stars, nearest color, median color and flux gaps (mag)",
              np.nanpercentile(summary, [0, 50, 100], axis=0).round(3))
    for band in (502, 657):
        stack = z[k + str(band)]
        for tag, q in [
            ("local", fit(tests[0], m, stack)[0]),
            ("plus blue", fit(tests[1], m, stack)[0]),
            ("450 mas crop", aperture_edge(d, stack)),
            ("crop plus matched blue", aperture_edge(tests[1], stack)),
        ]:
            result = growth(q, age, w)
            print(k, band, tag, "static, expanding, gain", result[2:].round(6))
            assert result[-1] > 0


def check(z, k, audit):
    d, ctrl = objects(z, k)
    assert z[k + "ids"][0] == NOVA[k] and len(set(z[k + "ids"])) == 33
    assert (np.diff(d["day"]) >= 0).all()
    m, day, t, w = sample(d)
    v = d["valid"]
    u = coverage(d)
    e = np.sqrt(points(d["v"][v], d["lsf"][v]))
    counts = [
        len(v),
        sum(v),
        sum(u),
        sum(m),
        sum(e > 0.10),
        sum(e[m[v]] > 0.10),
        len(set(groups(day))),
    ]
    print(k, counts, "reject histogram", np.bincount(d["reason"].astype(int)))
    sgr = k == "sgr"
    assert counts == (
        [72, 52, 50, 40, 50, 40, 10] if sgr else [111, 105, 102, 60, 99, 56, 27]
    )
    if sgr:
        assert np.all(e[d["age"][v] < 0] < 0.04)
        same = u & (np.abs((d["pa"] + 48 + 90) % 180 - 90) < 3)
        sizes = RADII[rings(d, same)[0].argmin(1)]
        np.testing.assert_array_equal(sizes, [190, 255, 295, 330])
        print(
            "matched directions",
            d["day"][same],
            sizes,
            np.sqrt(points(d["v"][same], d["lsf"][same])),
        )
        compare_radio(z, d)
    assert response_check(ctrl, z[k + "stars"]) == ((1005, 1) if sgr else (1604, 2))
    instrument_sensitivity(z, k, d, ctrl)
    q = rings(d, m)[0]
    s, r, delta = compare(q, t)
    print(
        "ring static/growing, gain",
        s,
        r,
        delta,
        "radius rate",
        365.25 * r / (HST[k] - DAY0[k]),
    )
    assert (s, r) == ((210, 165) if sgr else (125, 110))
    np.testing.assert_allclose(delta, 0.0227073 if sgr else 0.0102844, atol=1e-6)
    # The original ring estimates weight crossings equally. Check the dominance
    # of the 23-scan cluster using the same group weights as the HST forecast.
    grouped = compare(q, t, w)
    np.testing.assert_allclose(
        grouped, [195, 165, 0.039602] if sgr else [125, 110, 0.013730], atol=1e-6
    )
    print("group-balanced ring static and growing radii, gain", grouped)
    for subset, expected in [(m, 0 if sgr else 6), (u, 1 if sgr else 9)]:
        pair = repeat_pairs(d, subset)
        print(
            "same-view repeats: MJDs, angle gap, fitted radii, age and radius ratios, static/growing loss sums, adverse radius change",
            pair.round(5),
        )
        assert len(pair) == expected
        assert np.all(pair[:, 7] > pair[:, 8]) and np.all(pair[:, 9] >= 20)
        if subset is m and not sgr:
            np.testing.assert_allclose(
                np.median(pair[:, 5:7], axis=0), [1.90994, 1.85337], atol=1e-5
            )
        if subset is u and sgr:
            np.testing.assert_allclose(pair[0, 3:5], [205, 270])
    year = np.floor((day - 57023) / 365.25)
    print(
        "ring by dropped year",
        [compare(q[year != j], t[year != j])[1] for j in np.unique(year)],
    )
    for sign in (-20, 20):
        p = d["lsf"].copy()
        p[m] = shifted(d, m, sign)
        print("ring width change", sign, compare(rings(dict(d, lsf=p), m)[0], t))
    for b in (502, 657):
        h = z[k + str(b)]
        allq = fit(d, u, h)[0]
        primary = allq[m[u]]
        g = growth(primary, t, w)
        print(
            k,
            b,
            "best static scale, fixed loss, static loss, linear loss, gain",
            g.round(6),
        )
        expected = {
            ("sgr", 502): [0.05498, 0.00630],
            ("sgr", 657): [0.05877, 0.00842],
            ("del", 502): [0.01861, 0.00513],
            ("del", 657): [0.01848, 0.00465],
        }
        np.testing.assert_allclose(g[2:4], expected[k, b], atol=0.000012)
        print("equal scans", growth(primary, t, np.full(len(t), 1 / len(t))).round(5))
        for name, mask in [
            ("all", u),
            ("earlier", m & (d["age"] < 1)),
            ("later", m & (d["age"] >= 1)),
            ("1D only", m & (d["cl"] == 2)),
            ("2D only", m & (d["cl"] < 2)),
            ("outside late", u & (d["age"] > 1.5)),
        ]:
            if not mask.any():
                continue
            val = growth(allq[mask[u]], d["age"][mask], weights(d["day"][mask]))
            print(name, mask.sum(), val.round(6))
            if name != "earlier":
                assert val[-1] > 0
        for y in np.unique(year):
            ok = year != y
            assert growth(primary[ok], t[ok], weights(day[ok]))[-1] > 0
        law = powerlaw(primary, t, day)
        assert abs(law[1] - 1) < 0.06 and abs(law[0] - 1) < 0.04
        if not sgr:
            same = abs(d["day"] - 57828.25) < 1
            f = fit(d, same, h)[1]
            print(
                "central weights at forecast",
                1 - np.array([np.interp(1.128, SCALE, r) for r in f]),
            )
            print(
                "STIS day best scales",
                SCALE[primary[abs(day - 57828.25) < 1].argmin(1)],
            )
        if audit:
            audit_band(d, ctrl, z, k, b)
    if audit:
        alternatives(k, d)
        trial = calibrate(k, ctrl)
        assert (
            trial.shape == (144, 9)
            and max(trial[trial[:, 4] == 0, 7]) < 0
            and sum(trial[trial[:, 4] == 1, 7] > 0) == (72 if sgr else 71)
        )


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--write", action="store_true", help="refresh sizes.csv")
    args = parser.parse_args()
    with np.load("packet.npz", allow_pickle=False) as z:
        for k in NOVA:
            check(z, k, args.audit)
        w, scale = report_stis([z[k] for k in ("wave", "strip", "dq")], z["del502"])
        np.testing.assert_allclose(np.median(w[0, :12]), 109.56, atol=0.01)
        assert 1.005 < scale < 1.007 and min(w[0, :12]) > max(w[0, 12:])
        tab = ledger(z)
        path = Path("sizes.csv")
        if args.write:
            path.write_text(tab, encoding="ascii", newline="\n")
        else:
            assert path.read_text(encoding="ascii") == tab, (
                "per-crossing evidence differs"
            )
    print(
        "PASS: both nova image comparisons, all 183 packets, STIS and ALMA",
        "+ controls and rivals" if args.audit else "",
    )


if __name__ == "__main__":
    run()
