"""Offline replay of M87 photometric pattern motions. See REPRODUCE.md."""

import csv
from functools import lru_cache

import numpy as np

from align import X, Y, match, stats
from calibrate import RATES, forecast
from profiles import BOX, Compare, blur, displacement, peak
from rivals import alternatives, direct, duel

with open("visits.csv", encoding="utf8") as f:
    rows = list(csv.DictReader(f))
mjd = np.array([float(r["mjd"]) for r in rows])
years = 2000 + (mjd - 51544.5) / 365.25
archive = dict(np.load("jet.npz"))
groups = {
    "95": [0, 1],
    "06i": [2, 3, 4, 5, 6],
    "16a": [8],
    "16w": [7],
    "06v": [15, 31, 17, 18, 19],
    "17v": [20, 21, 22, 23, 24],
    "12u": [41, 42, 43, 44, 45],
    "17u": [46, 47, 48, 49, 50],
}
reserve = [9, 11, 12, 13]
color = [25, 26, 27, 28, 29]
webb = [57, 59, 60]


def registration():
    assert len(rows) == 61 and len({r["uri"] for r in rows}) == 61
    result = {}
    for i, r in enumerate(rows):
        assert int(r["id"]) == i
        try:
            v, hold, res, n, _train = match(archive["c2"], archive[f"c{i}"])
        except AssertionError:
            if r["status"] != "no tie":
                raise
            continue
        assert r["status"] != "no tie" and n >= 7
        np.testing.assert_allclose(archive[f"a{i}"], v, atol=1e-9)
        nuc = 1000 * np.linalg.solve((np.eye(2) + v[1:]).T, archive[f"n{i}"] - v[0])
        result[i] = np.r_[n, len(hold), stats(res), nuc]
    assert len(result) == 55
    return result


reg = registration()


@lru_cache(None)
def image(i, width=0.065, as_camera=None):
    if i in groups:
        usable = [a for a in groups[i] if rows[a]["status"] != "omit I"]
        stack = np.median([image(a, width) for a in groups[i]], axis=0)
        if len(usable) < len(groups[i]):
            keep = X >= 10.1
            stack[keep] = np.median([image(a, width)[keep] for a in usable], axis=0)
        return stack
    r = rows[i]
    stamp = archive[f"s{i}"] * archive[f"q{i}"]
    data = np.zeros_like(X)
    use = (abs(Y) <= 1.025) & (X >= 1.8) & (X <= (12.2 if i < 32 else 5.0))
    if r["status"] == "omit I":
        use &= X < 9.7
    data[use] = stamp.ravel()
    return blur(data, as_camera or r["camera"], width)


def date(i):
    return np.median(mjd[groups.get(i, [i])])


def compare(i, j, k):
    a, b = image(i), image(j)
    rates = forecast(a, b, k, (date(j) - date(i)) / 365.25)
    return np.r_[displacement(a, b, k), rates]


def table():
    for src, targets in [
        ("06i", reserve),
        ("16a", reserve),
        ("16w", reserve),
        ("06v", color),
        ("17v", color),
    ]:
        for i in targets:
            for k in BOX:
                if k == "I" and rows[i]["status"] == "omit I":
                    continue
                yield src, i, k
    for src, targets in [
        ("06i", webb + [58]),
        ("06v", [30, 32]),
        ("95", [13]),
        ("12u", [51, 53, 54, 55]),
        (40, [32]),
        ("06i", [36, 38]),
        ("06v", [33, 34, 35, 37, 40]),
    ]:
        for i in targets:
            yield src, i, "DW"


def export(target):
    # Results grouped by comparison, with all fixed-rival scores.
    with open(target, "w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "reference",
                "visit",
                "region",
                "dx_mas",
                "dy_mas",
                "loss",
                "static",
                "cx_mas",
                "cy_mas",
                "peak_x_mas",
                "peak_y_mas",
                "rates_masyr",
                "fixed_losses",
            ]
        )
        for src, i, k in table():
            z = compare(src, i, k)
            w.writerow(
                [
                    src,
                    i,
                    k,
                    *["" if not np.isfinite(x) else f"{x:.6f}" for x in z[:8]],
                    " ".join(map(str, RATES[k])),
                    " ".join(f"{x:.6f}" for x in z[8:]),
                ]
            )


def motion_scale(first, last, k, stress):
    shift = compare(first, last, k)[0]
    ids = groups.get(first, [first])
    rev = abs(shift + compare(last, first, k)[0]) / 2
    scatter = np.std([compare(m, last, k)[0] for m in ids])
    focus = abs(
        1000 * Compare(image(first, 0.080), image(last, 0.080), k).fit()[0] - shift
    )
    # For D-only follow-up stamps transfer the worst local-control shift from the full frames.
    if last >= 32 or any(m >= 32 for m in ids):
        local = max(
            abs(compare(s, l, "local")[0])
            for s, q in [("06i", reserve), ("06v", color)]
            for l in q
        )
    else:
        local = abs(compare(first, last, "local")[0])
    dual = abs(compare("16a", "16w", k)[0])
    align = max(reg[a][4] for a in ids + [last])
    return np.array(
        [10, stress[list(BOX).index(k)], dual, rev, scatter, focus, align, local]
    )


def bridge():
    """Retrospective. Give each intervening year equal weight, even with several colors."""
    from profiles import select
    from rivals import residual

    names = {41: "12u", 20: "17v", 46: "17u", 2: "06i", 15: "06v"}
    ids = [40, 41, 8, 7, 20, 46, 9, 25, 26, 51, 11, 27, 53, 57, 58, 12, 28, 54, 59]
    dates = mjd.copy()
    for k, v in names.items():
        dates[k] = date(v)
    year = np.floor(2000 + (dates - 51544.5) / 365.25)
    mask = select("DW")
    for ends in [[2, 13], [15, 32]]:
        frames = {i: image(names.get(i, i)) for i in ids + ends}
        result = duel(frames, ends, dates)
        assert len(result) == len(ids)
        blocks = sorted(set(year[ids]))
        # Add a third independently weighted, fixed location. Exclude its season and
        # the neighboring 2016-17 campaign from this head-to-head comparison.
        for j in ids:
            result[j].append(
                np.nan
                if year[j] in [2016, 2017]
                else residual(frames[j][mask], [frames[k][mask] for k in ends + [8]])
            )
        means = np.array(
            [
                np.mean([result[i] for i in ids if year[i] == ep], axis=0)
                for ep in blocks
            ]
        )
        yield ends, blocks, means


def year_scores(src, targets, k):
    losses = np.array([compare(src, i, k)[8:] for i in targets])
    yrs = np.floor(years[targets])
    return np.array([losses[yrs == y].mean(axis=0) for y in np.unique(yrs)])


def position(i):
    """Peak uncertainty describes measurement only. It does not cover changing identity."""
    ids = groups.get(i, [i])
    p = peak(image(i), "DW")[0]
    smoothed = peak(image(i, 0.080), "DW")[0]
    scale = max(
        0.018,
        abs(smoothed - p),
        max((reg[k][4] + abs(reg[k][2])) * 0.001 for k in ids),
        np.std([peak(image(k), "DW")[0] for k in ids]),
    )
    return 2000 + (date(i) - 51544.5) / 365.25, p, scale


def diagnostics(stress):
    for i in [*groups, 40, 51, 53, 54, 55, *reserve, *color, 30, 32, 57, 58, 59, 60]:
        p = position(i)
        print(
            i,
            "year, peak, scale, D peak gap",
            np.round([*p, p[1] - peak(image(i), "DE")[0]], 5),
        )
    for k in BOX:
        print(
            k,
            "x shifts",
            np.round(
                [
                    compare(i, j, k)[0]
                    for i, j in [
                        ("95", "06i"),
                        ("06i", "16a"),
                        ("06i", 13),
                        ("06v", 29),
                        ("16w", 13),
                        ("17v", 29),
                    ]
                ],
                1,
            ),
            "scales",
            np.round(
                [
                    motion_scale(i, j, k, stress).max()
                    for i, j in [("06i", 13), ("06v", 29)]
                ],
                2,
            ),
        )
    for src, targets in [
        ("06i", reserve),
        ("16a", reserve),
        ("16w", reserve),
        ("06v", color),
        ("17v", color),
    ]:
        for k in ["E", "DW", "FE", "EE"]:
            scores = year_scores(src, targets, k)
            print(src, k, scores.mean(axis=0).round(4), scores.argmin(axis=1))
        print(
            src,
            "E four pieces",
            np.round(
                [Compare(image(src), image(i), "E", True).fit() for i in targets], 4
            ),
        )
    for i, j in [
        ("06i", 13),
        ("06v", 29),
        ("06v", 32),
        (40, 32),
        ("06i", 60),
        ("12u", 55),
    ]:
        print(i, j, "stress terms", motion_scale(i, j, "DW", stress).round(2))
    for ends, blocks, means in bridge():
        print(
            ends,
            blocks,
            means.round(4),
            means[:, :2].mean(axis=0).round(5),
            means[np.isfinite(means[:, 2])].mean(axis=0).round(5),
        )


def distinct_sites():
    """Test repositioning vs a fixed downstream site using Hubble shapes only."""
    for width in (0.065, 0.080):
        for keys in [("06v", "17v", 25), ("06v", "17v", 26), ("06i", "16a", 9)]:
            planes = [image(i, width) for i in keys]
            times = np.array([2000 + (date(i) - 51544.5) / 365.25 for i in keys])
            scores = 100 * np.array(
                [
                    alternatives(planes, times, image(j, width), years[j])
                    for j in [*webb, 58]
                ]
            )
            average = scores[:3].mean(axis=0)
            print(
                "Stationary, 5.7, 8.5, added site at 2025/26/27 forecast (% loss)",
                keys,
                width,
                average.round(4),
                "F150W",
                scores[-1].round(4),
            )
            assert np.all(scores[:3, 2] < scores[:3, 0])
            if width == 0.065 and keys[-1] == 25:
                print("By Webb visit", scores.round(4))
                np.testing.assert_allclose(
                    average, [4.814, 1.400, 0.907, 1.208, 0.912, 0.849], atol=0.001
                )
                assert (scores[:3, 4] < scores[:3, 2]).sum() == 2
    # New pairwise ties, excluding a larger region around the axis for the repeat.
    result = direct(archive, rows)
    remote = direct(archive, rows, 5)
    np.testing.assert_allclose(result[0], [153.65, 147.68, 160.50], atol=0.03)
    np.testing.assert_allclose(result[-1], [144.09, 122.54, 154.55], atol=0.03)
    assert np.max(np.abs(result - remote)) < 2.4 and np.min(remote) > 100


def resolution_check():
    native = []
    for j in [57, 58, 59, 60]:
        pair = [peak(image(j, width), "DW")[0] for width in [0.020, 0.065]]
        print("Webb peak, no additional blur / working PSF", rows[j]["band"], pair)
        native.append(pair)
    np.testing.assert_allclose(
        native,
        [[4.214, 4.136], [4.102, 4.141], [4.218, 4.158], [4.227, 4.169]],
        atol=0.0006,
    )
    plane = Compare(image(40), image(32), "DW", plane=True).fit()[0] * 1000
    print("2008-26 DW with linear background, mas", plane)
    np.testing.assert_allclose(plane, 163.96, atol=0.05)
    for j, expected in [(57, [4.105, 4.214]), (60, [4.111, 4.227])]:
        h = image(j, 0.020)
        # Retrospective partition in the trough between the unsmoothed maxima.
        twin = [peak(np.where(u, h, -np.inf), "DW")[0] for u in [X <= 4.15, X > 4.15]]
        np.testing.assert_allclose(twin, expected, atol=0.0006)
        print(rows[j]["band"], "both maxima", twin)


def stability():
    from calibrate import test

    # New random streams, same camera pair. This tests numerical stability, not completeness.
    runs = np.array(
        [
            test(image("16a"), image("16w"), seed=s, stationary=True)[:, 0, 0]
            for s in range(1, 9)
        ]
    )
    scale = np.sqrt(np.mean(runs**2, axis=1))
    rms = np.sqrt(np.mean(runs**2))
    np.testing.assert_allclose(
        [scale.min(), scale.max(), rms, np.percentile(abs(runs), 95)],
        [43.22, 63.20, 50.93, 98.77],
        atol=0.2,
    )
    print(
        "DW 8 x 48 stationary rms by seed, pooled, p95, over 3 rms",
        scale,
        rms,
        np.percentile(abs(runs), 95),
        np.sum(abs(runs) >= 3 * rms),
    )


def run():
    import argparse

    from calibrate import floors, summary, test

    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--audit", action="store_true")
    arg.add_argument("--export", metavar="CSV")
    args = arg.parse_args()
    if args.export:
        export(args.export)
    resolution_check()
    assert sum(v[1] for v in reg.values()) == 2869
    assert max(reg[j][4] for j in range(33) if j in reg) <= 8.4
    assert abs(compare("95", "06i", "EE")[0] - 101) < 0.2
    assert abs(compare("95", "06i", "FE")[0] - 55.3) < 0.2
    assert abs(compare("95", "06i", "I")[0] + 7.4) < 0.2
    for src, targets, loss in [
        ("06i", reserve, [0.2861, 0.0898, 0.2611, 0.4048]),
        ("06v", color, [0.2931, 0.0846, 0.2604, 0.4118]),
    ]:
        np.testing.assert_allclose(
            year_scores(src, targets, "E").mean(axis=0), loss, atol=0.0002
        )
        assert max(abs(compare(src, i, "local")[0]) for i in targets) < 3.8
        for i in targets:
            assert compare(src, i, "E")[8:].argmin() == 1
            assert compare(src, i, "DW")[8:].argmin() == 2
    assert len(list(table())) == 280
    for i in webb + [58]:
        z = compare("06i", i, "DW")
        pred = 8.5 * (date(i) - date("06i")) / 365.25
        assert z[8:].argmin() == 2 and position(i)[1] > 4.10 and abs(z[0] - pred) < 57
        print(
            rows[i]["band"],
            "predict, measure, peak, losses",
            np.round([pred, z[0], position(i)[1], *z[8:]], 4),
        )
    for src, j, dx, pk in [
        ("06i", 13, 178.2, 154.1),
        ("06v", 29, 198.3, 179.9),
        ("06v", 32, 191.4, 168.4),
        (40, 32, 173.7, 154.5),
        (40, 29, 181.0, 166.0),
        ("06i", 57, 164, 136.7),
        ("06i", 59, 182, 158.7),
        ("06i", 60, 187.3, 169.8),
        ("12u", 55, 119.1, 114.6),
    ]:
        z = compare(src, j, "DW")
        np.testing.assert_allclose(z[[0, 6]], [dx, pk], atol=0.15)
        dt = (date(j) - date(src)) / 365.25
        print(
            src,
            j,
            "years, shift, rate, apparent c, peak shift, centroid shift",
            np.round([dt, z[0], z[0] / dt, z[0] / (dt * 3.79), z[6], z[4]], 3),
        )
    assert 4.00 < position(40)[1] < 4.02
    assert compare("95", 13, "DW")[0] > 249.9
    assert compare("06v", 32, "DW")[8:].argmin() == 2
    for ends, blocks, means in bridge():
        assert len(blocks) == 7 and means[:, 0].mean() > 1.8 * means[:, 1].mean()
        assert np.nanmean(means[:, 2]) < 0.015
    distinct_sites()
    if args.audit:
        stability()
        sim = test(image("16a"), image("16w"))
        stress = floors(sim)
        np.testing.assert_allclose(stress[[1, 5]], [82, 56.94], atol=0.15)
        exceed = abs(sim[:, 0, :]) >= 3 * stress
        assert exceed[:, 5].sum() == 1 and exceed[:, 3:11].any(axis=1).sum() == 5
        summary(sim)
        for i in webb:
            alt = Compare(image("06i"), image(i, as_camera="uvis"), "DW").fit()
            print("Webb as WFC3", i, "shift mas", round(1000 * alt[0], 2))
        for i in [30, 32, 40, 57, 58, 59, 60]:
            print("registration", i, reg[i].round(2))
        print("held-out matches incl reference", sum(v[1] for v in reg.values()))
        for s, i in [("06i", 13), ("06v", 29), ("06v", 32), (40, 32)]:
            dy = compare(s, i, "DW")[1]
            print("transverse", s, i, round(dy, 1), "mas")
        for i, j in [("06i", 13), ("06v", 29), ("06v", 32), (40, 32)]:
            assert compare(i, j, "DW")[0] > 3 * motion_scale(i, j, "DW", stress).max()
        diagnostics(stress)
    print(
        "PASS | 61 mosaics, 55 ties, four main and five color visits, three Webb predictions plus F150W."
    )


if __name__ == "__main__":
    run()
