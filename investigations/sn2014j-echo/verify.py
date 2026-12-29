"""Reconstruct each calibration, field test, and competing dust forecast."""

import json
from pathlib import Path

import numpy as np

from echo import (
    EARLY,
    LATE,
    PC,
    angular_test,
    center,
    completeness,
    decode,
    depth,
    differ,
    differential,
    estimate,
    full_null,
    limit,
    location,
    measurement,
    plane,
    profiles,
    radius,
    ridge,
    tilted,
)


def load():
    log = json.loads(Path("exposures.json").read_text())
    with np.load("fields.npz") as f:
        images = {k: decode(f[k]) for k in f}
    cc = center(images["216"])
    days = {
        k: np.mean(
            [r["mjd"] + r["duration"] / 172800 - 56690 for r in log if r["key"] == k]
        )
        for k in ["before", *EARLY, *LATE, "uvpre", "uv", "redpre", "red"]
        if k in images
    }
    return log, images, cc, days


def train(images, cc, days):
    series = {}
    observations = []
    for k in EARLY:
        d, par = differ(images[k], images["before"])
        p, best, z = estimate(d, cc, days[k])
        r = radius(228, days[k])
        known, ctrl = angular_test(d, cc, r)
        other = angular_test(d, cc, radius(330, days[k]))[0]
        row = {
            "field": par,
            "peaks": best,
            "depth": z,
            "profile": p,
            "flat": known,
            "rival": other,
        }
        if k in ["216", "365", "1415"]:
            raw = full_null(d, cc)
            row["full"] = np.array([len(raw), sum(raw >= best[0, 1]), raw.max()])
        if k in ["365", "1415"]:
            row["recover"] = completeness(d, cc, r, limit(ctrl, 0.01))
        series[k] = row
        if k != "216":
            observations.append((days[k], best[1:, 0]))
    par = plane(observations)
    jack = np.array(
        [
            plane(observations[:i] + observations[i + 1 :])
            for i in range(len(observations))
        ]
    )
    return series, par, jack


def validate(images, cc, days, k, par, jack, fraction=0.70):
    t = days[k]
    alpha = 0.01 if k == "4073" else 0.05
    d, match = differ(images[k], images["before"])
    m = measurement(d, cc, t, alpha, fraction)
    rf = radius(228, t)
    m["local"] = location(d, cc, rf)
    m["tilt"] = tilted(par, t)
    m["jack"] = np.std([tilted(p, t) for p in jack], axis=0) * np.sqrt(len(jack) - 1)
    m["match"] = match
    m["pre"] = np.array(
        [
            angular_test(differ(images[k], images[s])[0], cc, rf, fraction)[0]
            for s in ["beforea", "beforeb"]
        ]
    )
    main = m["228"]
    m["pair"] = np.array(
        [
            profiles(differ(images[k + tag], images["before"])[0], cc, [main[0]])[0]
            for tag in ("a", "b")
            if k + tag in images
        ]
    )
    m["gate"] = np.array(
        [
            main[1] > 0,
            main[2] <= alpha,
            np.sum(main[5:] > 0) >= 3,
            main[1] > main[4],
            main[1] > m["330"][1],
            k != "4073" or (len(m["pair"]) == 2 and all(q[0] > 0 for q in m["pair"])),
        ]
    )
    return m


def sectors(d, cc, r):
    # Retrospective resolution check. Take the maximum across the five sector
    # medians and the entire radial window for every displaced comparison.
    from echo import arcs, controls, median

    rad, data, _, ok = arcs(d, r, np.vstack([cc, controls(cc)]))
    assert ok[0]
    values = median(data.reshape(len(data), len(rad), 5, 22), 3)
    maxima = np.nanmax(values, axis=1)
    ctrl = np.nanmax(maxima[1:], axis=1)
    return np.c_[
        rad[np.nanargmax(values[0], axis=0)],
        maxima[0],
        (ctrl[:, None] >= maxima[0]).sum(axis=0),
    ], len(ctrl)


def crosscheck(images, cc, days, k):
    # Different camera/time background. Also compare rival dates at the known position.
    r = radius(228, days[k])
    d = differ(images[k], images["1415"])[0]
    old = angular_test(d, cc, r)
    return old[0], sectors(differ(images[k], images["before"])[0], cc, r)


def coverage(d, cc, r, span=12):
    from echo import controls, samples

    grid = r + np.arange(-span, span + 1) * 0.01
    a, b = samples(d, grid, np.vstack([cc, controls(cc)]))
    n = np.sum(np.isfinite(a - b), 2).min(1)
    return np.array([n[0], np.sum(n[1:] >= 77)])


def color(images, cc, days, log, band):
    # The optical result dictated the depth, but no UV data set it.
    d, match = differ(images[band], images[band + "pre"])
    t = days[band]
    r = radius(220.13, t)
    alt = radius(330, t)
    cov = np.array([coverage(d, cc, x) for x in (r, alt)])
    reg = (
        np.max([row["std_pix"] for row in log if row["key"] == band + "pre"], axis=0)
        * 0.04
    )
    print(band, "coverage and quadrant scatter (arcsec)", cov, reg)
    if min(cov[:, 0]) < 77 or max(reg) >= 0.04:
        return {"gate": np.array([False]), "coverage": cov, "registration": reg}
    q, ctrl = angular_test(d, cc, r)
    other, compare = angular_test(d, cc, alt)
    out = {
        "flat": q,
        "rival": other,
        "control": ctrl,
        "control330": compare,
        "match": match,
        "coverage": cov,
        "registration": reg,
        "local": location(d, cc, r),
        "recover": completeness(d, cc, r, limit(ctrl, 0.025)),
        "original": completeness(d, cc, r, limit(ctrl, 0.05)),
    }
    out["gate"] = np.array(
        [q[1] > 0, q[2] <= 0.025, np.sum(q[5:] > 0) >= 3, q[1] > q[4], q[1] > other[1]]
    )
    return out


def stationary_test(im, cc, rf):
    # Retrospective. Repeat the *2025* search at the same radius on every
    # earlier optical date, regardless of where the early echo was then.
    early = np.array(
        [angular_test(differ(im[k], im["before"])[0], cc, rf)[0][1] for k in EARLY]
    )
    print("Maximum in March window at each earlier epoch", early)
    assert max(early) < 0.89
    for target, ref, expected in [
        ("4073", "before", [2.276, 2.387, 0]),
        ("4073", "1415", [2.286, 2.143, 0]),
        ("4073a", "beforea", [2.296, 2.763, 0]),
        ("4073b", "beforeb", [2.316, 2.720, 0]),
        ("beforea", "beforeb", [2.436, 1.370, 10]),
    ]:
        d, _ = differ(im[target], im[ref], outside=cc)
        row = ridge(d, cc, rf)
        print(
            "Local ridge, radius/contrast/control count/N/arc/opposite",
            target,
            ref,
            row,
        )
        np.testing.assert_allclose(row[:3], expected, atol=0.001)
        if target.startswith("4073"):
            assert (
                row[2] == 0 and row[3] == 360 and abs(row[0] - rf) < 0.05 and row[1] > 2
            )
        else:
            assert row[2] >= 10


def audit():
    from echo import tau

    log, im, cc, t = load()
    roots = {v["root"] for v in log}
    assert len(roots) == len(log) == 89 and all(len(row["sha256"]) == 64 for row in log)
    assert all(
        a.shape == (601, 601) and np.isfinite(a).mean() > 0.45 for a in im.values()
    )
    assert max(abs(np.subtract(cc, center(im["365"])))) < 0.003
    assert all(row["correlation"] > 0.32 for row in log)
    print(
        "Delay, peak radius, brightness, effective depth, sector scatter, broad controls (n, exceed, max)"
    )
    series, par, jack = train(im, cc, t)
    for k, m in series.items():
        best = m["peaks"]
        print(
            k,
            *np.round([t[k], *best[0], m["depth"][0], best[1:, 0].std(ddof=1)], 3),
            m.get("full", ""),
        )
        if "recover" in m:
            print("benchmark recovery at 4", m["recover"][8:10, 3])
    early = np.array([series[k]["peaks"][0, 0] for k in EARLY])
    np.testing.assert_allclose(
        early, [0.53, 0.69, 0.83, 0.95, 1.06, 1.13, 1.20, 1.28, 1.36], atol=0.006
    )
    assert (
        np.all(np.diff(early) > 0)
        and max(abs(early[:2] - [radius(228, t[k]) for k in EARLY[:2]])) < 0.12
    )
    print("Early plane", par)
    late = {}
    for k in LATE:
        d = differ(im[k], im["before"])[0]
        cov = np.array([coverage(d, cc, radius(z, t[k])) for z in (228, 330)])
        eligible = np.all(cov[:, 0] >= 77)
        # Preserve the coverage decision independently of the retrospective readout.
        assert eligible == (k == "4073")
        print(k, "coverage (min pairs, sites)", cov, "eligible", eligible)
        fraction = 0.70 if eligible else 0.60
        m = validate(im, cc, t, k, par, jack, fraction)
        late[k] = m
        print(k, "primary" if eligible else "60% retrospective only")
        for z in ["228", "330"]:
            q = m[z]
            null = m["null" + z]
            print(z, np.round(q, 4), "as high", sum(null >= q[1]), "max", max(null))
        print(
            "local sectors",
            m["local"][1:, 0],
            "tilted forecast",
            m["tilt"],
            "jackknife",
            m["jack"],
        )
        print(
            "template halves",
            m["pre"][:, 0],
            "visit halves",
            m["pair"][:, 0] if len(m["pair"]) else "n/a",
        )
        print(
            "decision",
            eligible and all(m["gate"]),
            "tests at stated coverage",
            m["gate"],
        )
        print("rank recovery (amplitude, broken, trials, above)", m["recover"])
        print(
            "2017 reference",
            angular_test(differ(im[k], im["1415"])[0], cc, radius(228, t[k]), fraction)[
                0
            ],
        )
    march, october = [late[k] for k in LATE]
    assert all(march["gate"]) and not october["gate"][1]
    np.testing.assert_allclose(
        [march["228"][0], march["228"][1], march["330"][1]],
        [2.27586, 3.166, 0.1386],
        atol=0.001,
    )
    assert (
        sum(march["null228"] >= march["228"][1]) == 0 and len(march["null228"]) == 360
    )
    assert (
        sum(october["null228"] >= october["228"][1]) == 35
        and len(october["null228"]) == 314
    )
    assert np.all(march["recover"][6:8, 3] == [180, 156])
    print(
        "Injection columns: peak, broken, n, recovered, 16/50/84 percentiles of peak radius error"
    )
    displaced = completeness(
        differ(im["4073"], im["before"])[0],
        cc,
        radius(228, t["4073"]),
        limit(march["null228"], 0.01),
        offset=-0.04,
    )
    print("Off-center injection sensitivity", displaced[6:10])
    a = full_null(differ(im["4073"], im["before"])[0], cc)
    print(
        "March broad search", march["peaks"][0], sum(a >= march["peaks"][0, 1]), len(a)
    )
    wfc3, (arc, n) = crosscheck(im, cc, t, "4073")
    print("sector peaks and counts against maximum over five", arc, n)
    assert (
        wfc3[2] < 0.005 and n == 360 and np.array_equal(arc[:, 2], [102, 2, 2, 2, 15])
    )
    day = t["4073"]
    stationary_test(im, cc, radius(228, day))
    r = march["228"][0]
    z = depth(r, day)
    print(
        "forecast rms flat, tilted, distant",
        [
            (np.mean((march["local"][1:, 0] - y) ** 2)) ** 0.5
            for y in (radius(228, day), march["tilt"], radius(330, day))
        ],
    )
    split = []
    for post, pre in [("4073a", "beforea"), ("4073b", "beforeb"), ("4073b", "1415")]:
        q, v = angular_test(differ(im[post], im[pre])[0], cc, radius(228, day))
        print("disjoint cross-check", post, pre, q[:2], sum(v >= q[1]), len(v))
        split.append(q[0])
        assert q[2] <= 0.01
    # Equal independent error scales implied by the separation of the two disjoint fits.
    # A warning about the peak statistic, not a precision estimate from two samples.
    floor = max(0.04, np.std(march["local"][1:, 0], ddof=1))
    stress = max(floor, abs(split[0] - split[1]) / np.sqrt(2))
    distance = r * PC
    for e in [floor, stress]:
        print(
            "arcsec, R, R error, depth, radius term, distance term (pc)",
            e,
            distance,
            PC * e,
            z,
            (depth(r + e, day) - depth(r - e, day)) / 2,
            (z + tau(day) / 2) * 2 * 0.04 / 3.53,
        )
    print(
        "central chord pc",
        2 * distance * np.sin(np.deg2rad(22)),
        "apparent sweep in c",
        (r - early[-1]) * PC / tau(day - t["1415"]),
    )
    assert abs(z - 220.13) < 0.1 and abs(distance - 38.95) < 0.01
    print(
        "Effective depth for ±30 day flash-age shift",
        depth(r, day + np.array([-30, 30])),
    )
    print(
        "If a comparable layer continues to 2028-02-01",
        radius(z, 61802 - 56690),
        radius(330, 61802 - 56690),
        radius(228, 61802 - 56690),
        radius(depth(r + stress, day), 61802 - 56690) - radius(z, 61802 - 56690),
    )
    delta = october["local"][1:, 0] - march["local"][1:, 0]
    print(
        "diagnostic shifts, mean and sector scatter",
        delta,
        delta.mean(),
        delta.std(ddof=1),
    )
    print("updated prediction", radius(z, t["4275"]), "shift", radius(z, t["4275"]) - r)
    for layer in [228, 220.13]:
        mid = np.mean([radius(layer, t[k]) for k in LATE])
        try:
            differential(im["4275"], im["4073"], cc, mid)
        except ValueError as exc:
            print(mid, "frozen direct test:", exc)
        else:
            raise AssertionError("unexpected coverage")
        v, _ = differential(im["4275"], im["4073"], cc, mid, 0.60)
        print("60% diagnostic", v[0], sum(v[1:] >= v[0]), len(v) - 1)
        assert (sum(v[1:] >= v[0]), len(v) - 1) == (
            (10, 309) if layer == 228 else (3, 314)
        )
    # Retrospective. Reuse the original transforms and control centers.
    assert [f["root"] for f in log if f["key"] == "4073"][-1] == "jfeo02awq"
    for key, ref, day, expected, count in [
        ("march3", "before", "4073", [2.276, 3.346, 0.200], 0),
        ("oct80", "before80", "4275", [2.293, 1.796, 0.379], 3),
    ]:
        d = differ(im[key], im[ref])[0]
        r = radius(228, t[day])
        a, c = angular_test(d, cc, r)
        b, _ = angular_test(d, cc, radius(330, t[day]))
        print(
            "reduction sensitivity",
            key,
            a,
            "330 pc",
            b[1],
            "sites",
            sum(c >= a[1]),
            len(c),
        )
        np.testing.assert_allclose([a[0], a[1], b[1]], expected, atol=0.002)
        assert len(c) == 360 and sum(c >= a[1]) == count
    np.testing.assert_array_equal(coverage(d, cc, r), [100, 360])
    np.testing.assert_allclose(a[4], 0.220, atol=0.002)
    v, _ = differential(
        im["oct80"], im["4073"], cc, np.mean([radius(228, t[k]) for k in LATE])
    )
    print("revised mask direct test", v[0], sum(v[1:] >= v[0]), len(v) - 1)
    assert len(v) == 361 and sum(v[1:] >= v[0]) == 84
    np.testing.assert_allclose(v[0], 0.440, atol=0.002)
    for band in ["uv", "red"]:
        m = color(im, cc, t, log, band)
        print(band, t[band], m["gate"])
        if "flat" in m:
            q = m["flat"]
            print(
                "primary", q, "as high", sum(m["control"] >= q[1]), "rival", m["rival"]
            )
            print("0.025 field cut", m["recover"], "0.05 cut", m["original"][:, 3])
            if band == "uv":
                assert not all(m["gate"]) and abs(q[1] - 0.253) < 0.002
                assert sum(m["control"] >= q[1]) == 259
            else:
                assert not all(m["gate"]) and abs(q[1] - 0.8346) < 0.002
                assert sum(m["control"] >= q[1]) == 40 and len(m["control"]) == 265
        else:
            raise AssertionError("Unexpected support loss")
    print("PASS: SN 2014J optical arc, independent tests, coverage and motion limits")


if __name__ == "__main__":
    audit()
