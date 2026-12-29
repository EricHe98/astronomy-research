"""Replay Hubble shadow displacements and their physical scale offline."""

import argparse

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

from motion import (
    HALF,
    MODEL,
    REF,
    STEP,
    X,
    Y,
    accepted,
    artificial,
    fit,
    measure,
    summarize,
    vectors,
)

PAIRS = ("am", "ag", "mg", "ar", "mr", "wg", "wm", "wr", "ea", "eg", "ba", "bg")
FREE = 1000 / (REF - 1054.5)
GAS = 1000 / (REF - 1105.5)


def load():
    d = pd.read_csv("catalog.csv")
    assert d.n.tolist() == list(range(1, 93))
    with np.load("patches.npz") as f:
        data = {key: f[key] for key in f.files}
    for k in "ebwamgr":
        a = data[k].astype(float)
        a[a == -32768] = np.nan
        data[k] = (a + data[k + "_sky"][:, None, None]) / 4096
        assert a.shape == (92 if k in "br" else 184, 97, 97)
    return d, data, pd.read_csv("visits.csv")


def unpack(d):
    return d[["x", "y"]].to_numpy(), d.r.to_numpy(), d.field.to_numpy()


def pair(data, d, code, **kw):
    x, r, g = unpack(d)
    a, b = code
    t0, t1 = [data[k + "_epoch"][:92] for k in code]
    p = measure(data[a][:92], data[b][:92], r, **kw)
    return record(x, g, p, t0, t1)


def record(x, g, p, t0, t1, ok=None):
    if ok is None:
        ok = accepted(p)
    v = vectors(x, p[:, :2], t0, t1)
    s = summarize(p, x, g, t0, t1, ok)
    return {"mask": ok, "v": v, "p": p, "t0": t0, "t1": t1, "s": s}


def rate(x, v, ok):
    return fit(x[ok], v[ok])[0]


def rms(v):
    return np.sqrt(np.mean(np.sum(v**2, axis=-1)))


def plate_uncertainty(d, data, visits, code, out):
    # HC3 influence of each astrometric reference. Keep the larger variance
    # from independent detections or perfectly shared signs for the same star.
    x, _, _ = unpack(d)
    good = out["mask"]
    dx = x[good] - x[good].mean(0)
    jac = dx / np.sum(dx**2)
    idx, stars = data["index"], data["stars"]
    influences = []
    for sign, k in zip([-1, 1], code, strict=True):
        for j, w in zip(
            visits.index[(visits.band == k) & visits.use],
            data[k + "_weight"],
            strict=True,
        ):
            select = idx[:, 0] == j
            z = stars[select]
            assert len(z) == visits.nref[j]
            a = np.column_stack([np.ones(len(z)), z[:, :2] / 100])
            inv = np.linalg.pinv(a)
            e = z[:, 2:] / (1 - np.sum(a * inv.T, axis=1))[:, None]
            np.testing.assert_allclose(
                1000 * np.sqrt((e**2).mean()), visits.scatter_mas[j], atol=1e-6
            )
            fac = (visits.epoch[j] - MODEL) / (REF - MODEL)
            m = np.column_stack([np.ones(good.sum()), x[good] * fac / 100])
            coef = sign * w[:92][good] * 1000 / (out["t1"] - out["t0"])[good]
            effect = ((jac * coef[:, None]).T @ m @ inv).T
            influences.extend(zip(idx[select, 1], (effect * e).sum(1), strict=True))
    a = pd.DataFrame(influences, columns=["id", "effect"])
    return max(np.linalg.norm(a.effect), np.linalg.norm(a.groupby("id").effect.sum()))


def restore(a, x, epoch, year=None):
    # Map the expanding stamps back to the fixed tangent plane (year=None),
    # or change only the within-patch dilation. No new photons are introduced.
    out = []
    for im, pos, t in zip(a[:92], x, epoch[:92], strict=True):
        f = (t - MODEL) / (REF - MODEL)
        scale = 1 if year is None else (t - year) / (REF - year)
        shift = pos * (1 / f - 1) / STEP if year is None else [0, 0]
        out.append(
            map_coordinates(
                im,
                [HALF + shift[1] + Y * scale / f, HALF + shift[0] + X * scale / f],
                order=1,
                cval=np.nan,
            )
        )
    return np.array(out)


def absolute(d, data, code="mg"):
    x, r, _g = unpack(d)
    t0, t1 = [data[k + "_epoch"][:92] for k in code]
    # Stationary and even inward-moving features are in this search.
    p = measure(
        restore(data[code[0]], x, t0), restore(data[code[1]], x, t1), r, extent=33
    )
    v = 1000 * p[:, :2] / (t1 - t0)[:, None]
    ok = accepted(p)
    return ok, v, fit(x[ok], v[ok])


def screen(d, data, visits):
    x, _r, _g = unpack(d)
    results = {}
    for code in PAIRS:
        a = pair(data, d, code)
        results[code] = a
        ok = a["mask"]
        v = a["v"]
        print(
            code,
            np.round(a["s"], 5),
            "outward",
            sum((x[ok] * v[ok]).sum(1) > 0),
            "plate",
            round(plate_uncertainty(d, data, visits, code, a), 5),
            flush=True,
        )
    return results


def compare(d, data, res):
    x, _r, g = unpack(d)
    old = d[["pmx", "pmy"]].to_numpy() * 1000
    for code in ["ag", "mg", "wm", "wg", "eg"]:
        a = res[code]
        ok = a["mask"]
        v = a["v"]
        eq = 1 / np.bincount(g[ok])[g[ok]]
        u = x[ok] - np.average(x[ok], weights=eq, axis=0)
        sep = ok.copy()
        for i in np.flatnonzero(ok):
            if sep[i]:
                sep[i + 1 :] &= np.linalg.norm(x[i + 1 :] - x[i], axis=1) > 4.8
        print(
            code,
            "fixed",
            np.sum(x[ok] * v[ok]) / np.sum(x[ok] ** 2),
            "equal",
            np.sum((u * v[ok]).sum(1) * eq) / np.sum((u * u).sum(1) * eq),
            "separated",
            sum(sep),
            rate(x, v, sep),
            "previous",
            fit(x[ok], old[ok]),
            "resid",
            np.std(v[ok] - old[ok], axis=0),
        )
    for c1, c2 in [
        ("wm", "ag"),
        ("am", "mg"),
        ("mg", "wg"),
        ("wm", "mg"),
        ("mg", "mr"),
        ("ag", "ar"),
        ("wg", "wr"),
    ]:
        a, b = res[c1], res[c2]
        k = a["mask"] & b["mask"]
        v, u = a["v"], b["v"]
        print(
            c1,
            c2,
            k.sum(),
            rate(x, v, k),
            rate(x, u, k),
            "RMS",
            rms(v[k] - u[k]),
            np.percentile(np.linalg.norm(v[k] - u[k], axis=1), [50, 90, 100]),
        )
        if c1 == "am":
            for pred in [
                np.zeros_like(x),
                FREE * x,
                GAS * x,
                x * a["s"][2] + a["s"][5:7],
                v,
            ]:
                print(
                    "forecast rms",
                    rms((u - pred)[k]),
                    rms((u - pred)[k] * (b["t1"] - b["t0"])[k, None]),
                )
    k = res["ag"]["mask"]
    for code in ["mg", "wm", "wg", "eg"]:
        v = res[code]["v"]
        ok = res[code]["mask"]
        print("membership", code, rate(x, v, ok & k), rate(x, v, ok & ~k))
    j = res["mg"]["mask"]
    print(
        "speeds", np.percentile(np.linalg.norm(res["mg"]["v"][j], axis=1), [0, 50, 100])
    )
    for n in [1, 12, 16, 20, 22, 39, 45, 67, 83]:
        print(
            n,
            d.speed[n - 1],
            *[
                round(np.linalg.norm(a["v"][n - 1]), 2) if a["mask"][n - 1] else "-"
                for a in res.values()
            ],
        )
    for c in ["am", "ag", "mg", "wm", "wg"]:
        k = res[c]["mask"]
        a = res[c]
        print(
            c,
            "region",
            np.where(
                k & (np.linalg.norm(a["v"] - a["s"][2] * x - a["s"][5:7], axis=1) > 8)
            )[0]
            + 1,
            "failures",
            d.n[(a["p"][:, 4] >= 0.78) & ~k].tolist(),
        )


def sensitivity(d, data, res, code):
    x, r, g = unpack(d)
    a = res[code]
    v, k = a["v"], a["mask"]
    tests = {}
    for tag, opts in [
        ("wide", {"extent": 23}),
        ("core", {"size": 0.76}),
        ("large", {"size": 1.24}),
        ("blur", {"sig": 1.85, "outer": 12}),
        ("signed", {"negative": False}),
    ]:
        m = pair(data, d, code, **opts)
        common = m["mask"] & k
        tests[tag] = [m["s"][0], m["s"][2], rms((m["v"] - v)[common])]
    for tag, lim, back in [("strict", 0.85, 0.04), ("loose", 0.65, 0.12)]:
        ok = accepted(a["p"], lim, back)
        tests[tag] = [ok.sum(), rate(x, v, ok), 0]
    for year in (1054.5, 1105.5):
        t0, t1 = a["t0"], a["t1"]
        b, c = code
        p = measure(restore(data[b], x, t0, year), restore(data[c], x, t1, year), r)
        m = record(x, g, p, t0, t1)
        tests[str(year)] = [m["s"][0], m["s"][2], rms((m["v"] - v)[k & m["mask"]])]
    print(
        code,
        "variations (N, slope, common vector rms)",
        {i: np.round(j, 5).tolist() for i, j in tests.items()},
        flush=True,
    )
    return max(abs(t[1] - a["s"][2]) for t in tests.values())


def injection(d, data, code, seed=683, verbose=True):
    x, r, g = unpack(d)
    _a, _b = code
    t0, t1 = [data[k + "_epoch"][92:] for k in code]
    u, v = [data[k][92:] for k in code]
    blank = measure(u, v, r)
    # Different objects at the two dates, matched only within the footprint.
    present = np.flatnonzero(blank[:, 4] >= 0.78)
    swap = measure(u[present], v[np.roll(present, 1)], r[present])
    print(
        code,
        "nearby, accepted, mismatched accepted",
        len(present),
        accepted(blank).sum(),
        accepted(swap).sum(),
        flush=True,
    )
    biases = []
    for year in (1000.0, 1054.5, 1105.5, 1170.0):
        p, z = artificial(x, u, v, t0, t1, r, year, seed=seed)
        ok = accepted(p)
        s = summarize(p, x, g, t0, t1, ok)
        error = np.linalg.norm((p[:, :2] - z)[ok], axis=1)
        delta = s[2] - 1000 / (REF - year)
        biases.append(delta)
        if verbose:
            print(
                code,
                year,
                ok.sum(),
                "year out, bias, vector error quantiles",
                np.round([s[4], delta, *np.percentile(error, [50, 90])], 5),
                flush=True,
            )
    assert abs(biases[2] - biases[1]) < GAS - FREE
    return np.max(np.abs(biases))


def audit(d, data, visits, res):
    x, _r, _g = unpack(d)
    ok, v, (a, b) = absolute(d, data)
    k = ok & res["mg"]["mask"]
    print(
        "Fixed sky",
        ok.sum(),
        a,
        b,
        (np.sum(v[ok] * x[ok], 1) > 0).sum(),
        k.sum(),
        rms((v - res["mg"]["v"])[k]),
        flush=True,
    )
    assert ok.sum() == 72 and k.sum() == 72 and np.all(np.sum(v[ok] * x[ok], 1) > 0)
    for code in ("ea", "ba"):
        same, vel, _ = absolute(d, data, code)
        use = same & res["mg"]["mask"]
        duration = (res[code]["t1"] - res[code]["t0"])[use, None]
        forecasts = [
            d[["pmx", "pmy"]].to_numpy() * 1000,
            res["mg"]["v"],
            x * FREE,
            x * GAS,
        ]
        score = [rms((vel - u)[use] * duration) for u in forecasts]
        print("Fixed sky, common N, old, new, coast, gas", code, use.sum(), score)
        assert use.sum() >= 10 and score[1] < score[0]
    budgets = {}
    for code in ["ag", "mg", "wg", "wm", "eg"]:
        out = res[code]
        s = out["s"]
        plate = plate_uncertainty(d, data, visits, code, out)
        fake = injection(d, data, code)
        method = sensitivity(d, data, res, code)
        budgets[code] = [fake, method]
        budget = [s[3], plate, fake, method]
        sigma = np.linalg.norm(budget)
        print(
            code,
            "budget",
            np.round(budget, 6),
            "total, coasting contrast, gas contrast",
            sigma,
            (s[2] - FREE) / sigma,
            (s[2] - GAS) / sigma,
            flush=True,
        )

    return budgets


def backcast(d, res):
    x, _r, g = unpack(d)
    for code in ["ea", "ba"]:
        z = res[code]
        q = res["mg"]
        k = z["mask"] & q["mask"]
        predictions = [
            x * 0,
            FREE * x,
            GAS * x,
            d[["pmx", "pmy"]].to_numpy() * 1000,
            q["v"],
        ]
        print(code, "1990s to 2003, common N, rms mas/yr then mas")
        dr = np.array([(v - z["v"])[k] for v in predictions])
        print(
            k.sum(),
            np.round([rms(row) for row in dr], 4),
            np.round([rms(row * (z["t1"] - z["t0"])[k, None]) for row in dr], 4),
        )
        print(
            "fields",
            np.unique(g[k]),
            "new vs published wins",
            sum(np.linalg.norm(dr[-1], axis=1) < np.linalg.norm(dr[-2], axis=1)),
        )
        early = z["v"][k]
        duration = (z["t1"] - z["t0"])[k, None]
        for prediction in [
            predictions[3],
            predictions[3] * [np.cos(np.deg2rad(22.013)), 1],
            predictions[4],
            predictions[1],
            predictions[2],
        ]:
            delta = prediction[k] - early
            bulk = np.array([delta[g[k] != j].mean(0) for j in g[k]])
            print(
                "raw and training-field bulk-adjusted RMS",
                rms(delta * duration),
                rms((delta - bulk) * duration),
            )
        for j in np.unique(g[k]):
            i = g[k] != j
            print("without", j, round(rms(dr[-2][i]), 3), round(rms(dr[-1][i]), 3))


def shared_motion(d, res):
    """Challenge individual vectors with a common drift learned on other images.

    Train on all accepted vectors of one pairing, without using either test epoch.
    The two wide comparisons overlap in calendar time, but share no exposures.
    """
    x, _, fields = unpack(d)
    for train, test, count, expected in [
        ("mg", "ea", 34, [48.672, 43.249, 44.695, 44.027, 48.511]),
        ("mg", "ba", 34, [52.922, 45.250, 50.908, 49.822, 53.110]),
        ("wm", "eg", 53, [150.865, 112.442, 93.306, 89.752, 86.223]),
        ("wm", "bg", 52, [150.800, 109.735, 100.041, 95.103, 95.712]),
    ]:
        assert set(train).isdisjoint(test)
        src, dst = res[train], res[test]
        good, v = src["mask"], src["v"]
        both = good & dst["mask"]
        assert both.sum() == count
        h, offset = fit(x[good], v[good])
        predictions = [FREE * x]
        for fixed in (FREE, GAS):
            predictions.append(fixed * x + np.mean(v[good] - fixed * x[good], axis=0))
        predictions.extend([h * x + offset, v])
        dt = (dst["t1"] - dst["t0"])[both, None]
        err = np.array([(p - dst["v"])[both] for p in predictions])
        score = np.array([rms(e * dt) for e in err])
        np.testing.assert_allclose(score, expected, atol=0.001)
        print(
            "Vector transfer",
            train,
            test,
            count,
            "mas, coast / coast + shift / gas + shift / fit / individual",
            score,
        )
        # Drop a whole catalog field from the evaluation, keeping the original forecast.
        g = fields[both]
        margin = np.array(
            [
                [rms(e[g != i]) - rms(err[-1, g != i]) for i in np.unique(g)]
                for e in err[1:4]
            ]
        )
        print(
            "Fixed training set, omitted-test-field margins (mas/yr)",
            margin.min(1),
            margin.max(1),
        )
        if train == "mg":
            assert margin[0].max() < 0
        else:
            assert margin[2].min() < 0 < margin[2].max()


def per_knot(d, res):
    """Working scale per accepted green track, not a Gaussian error or a fit weight."""
    x, _, g = unpack(d)
    recent = res["mg"]
    v = recent["v"]
    ok = recent["mask"]
    spread = np.zeros(len(d))
    n = np.zeros(len(d), int)
    for code, a in res.items():
        if code == "mg" or "r" in code:
            continue
        m = ok & a["mask"]
        spread[m] = np.maximum(spread[m], np.linalg.norm((a["v"] - v)[m], axis=1))
        n[m] += 1
    scale = np.where(ok, np.maximum(spread, 6.1), np.nan)
    early = res["ea"]
    k = ok & early["mask"]

    # Fit each coordinate on its own accepted sample, then correlate only common residuals.
    def departures(a, axis):
        z = x[:, axis]
        use = a["mask"]
        u = a["v"][:, axis]
        return u[k] - np.polyval(np.polyfit(z[use], u[use], 1), z[k])

    corr = [
        np.corrcoef(departures(recent, j), departures(early, j))[0, 1] for j in range(2)
    ]
    slope = np.polyfit(v[ok, 0], d.pmx.to_numpy()[ok] * 1000, 1)[0]
    print("Early/recent residual r, published vs recent east slope", corr, slope)
    np.testing.assert_allclose([*corr, slope], [-0.0822, 0.3467, 1.3090], atol=0.0002)
    coast = FREE * x
    duration = (early["t1"] - early["t0"])[k, None]
    errors = []
    for p in [coast, v]:
        delta = (p - early["v"])[k]
        offset = np.array([delta[g[k] != i].mean(0) for i in g[k]])
        errors.append(rms((delta - offset) * duration))
    print(
        "Off-field drift calibrated on earlier images, coasting and individual (mas)",
        errors,
    )
    np.testing.assert_allclose(errors, [45.2, 49.0], atol=0.06)
    assert np.sum(scale > 6.1) == 24
    np.testing.assert_allclose(
        scale[[11, 15, 19, 21, 44]], [6.1, 6.1, 8.084, 7.181, 6.1], atol=0.001
    )
    return n, scale


def ledger(d, res):
    frames = []
    for code, a in res.items():
        p = a["p"]
        v = a["v"]
        reject = np.select(
            [p[:, 4] < 0.78, ~np.isfinite(p[:, 3]), p[:, 2] < 0.75, p[:, 3] >= 0.08],
            ["coverage", "peak", "correlation", "reverse"],
            default="keep",
        )
        assert np.array_equal(reject == "keep", a["mask"])
        frames.append(
            pd.DataFrame(
                {
                    "n": d.n,
                    "field": d.field,
                    "pair": code,
                    "t0": a["t0"],
                    "t1": a["t1"],
                    "status": reject,
                    "coverage": p[:, 4],
                    "corr": p[:, 2],
                    "reverse": p[:, 3],
                    "east": v[:, 0],
                    "north": v[:, 1],
                }
            )
        )
    tab = pd.concat(frames, ignore_index=True)
    n, scale = per_knot(d, res)
    tab.loc[tab.pair == "mg", "other_green"] = n
    tab.loc[tab.pair == "mg", "vector_scale_masyr"] = scale
    return tab


def output(d, data, vis, res, budgets):
    rows = []
    for code, a in res.items():
        row = dict(
            zip(
                (
                    "n",
                    "fields",
                    "slope",
                    "jackknife",
                    "year",
                    "bx",
                    "by",
                    "loo_min",
                    "loo_max",
                ),
                a["s"],
                strict=True,
            )
        )
        row["plate"] = plate_uncertainty(d, data, vis, code, a)
        if code in budgets:
            row["injection"], row["method"] = budgets[code]
            row["budget"] = np.linalg.norm(
                [row["jackknife"], row["plate"], *budgets[code]]
            )
        rows.append(dict(pair=code, **row))
    return {"motions.csv": ledger(d, res), "rates.csv": pd.DataFrame(rows)}


def checks(d, data, vis, res, products):
    x, _, g = unpack(d)
    assert len(vis) == 37 and vis["product"].is_unique and vis.use.all()
    assert vis.science_sha256.str.fullmatch("[0-9a-f]{64}").all()
    stars = vis[vis.band.isin(["a", "m"])]
    pulse = np.polyfit(stars.epoch, stars[["dx", "dy"]].to_numpy() * 1000, 1)[0] + [
        -11.513,
        2.302,
    ]
    np.testing.assert_allclose(pulse, [-10.86, 1.6], atol=0.01)
    print("Pulsar proper motion", pulse)
    counts = [39, 36, 87, 13, 36, 51, 56, 19, 35, 78, 36, 75]
    for code, n in zip(PAIRS, counts, strict=True):
        a = res[code]
        k = a["mask"]
        assert sum(k) == n and np.all(np.sum(a["v"][k] * x[k], axis=1) > 0)
    q = res["mg"]
    v = q["v"]
    ok = q["mask"]
    assert d.n[~ok].tolist() == [11, 25, 26, 67, 85]
    assert d.n[~np.logical_or.reduce([a["mask"] for a in res.values()])].tolist() == [
        11
    ]
    y = np.linalg.norm(v, axis=1)
    np.testing.assert_allclose(
        y[[0, 11, 15, 21, 38, 44]],
        [121.14, 104.40, 54.85, 52.12, 34.85, 68.49],
        atol=0.01,
    )
    print("Median transverse speed at 1.9 kpc", np.median(y[ok]) * 4.74047 * 1.90)
    # LSR velocities from Wootten et al. Table 3, western CO peak for CrN 20.
    for j, rv in [(12, 89), (16, -408), (20, -539), (22, -496), (45, -337)]:
        s = y[j - 1] * 4.74047 * 1.90
        print(
            "CrN, transverse, CO LSR, indicative space speed, tilt",
            j,
            s,
            rv,
            np.hypot(s, rv),
            np.degrees(np.arctan2(rv, s)),
        )
    np.testing.assert_allclose(v[15], [-50.99, -20.20], atol=0.01)
    print("CrN 16, east and north arcsec per decade", v[15] / 100)
    a = res["ea"]
    k = a["mask"] & ok
    assert k.sum() == 34 and len(np.unique(g[k])) == 5
    old = d[["pmx", "pmy"]].to_numpy() * 1000
    errors = np.stack(
        [
            np.linalg.norm((a["v"] - u)[k], axis=1) * (a["t1"] - a["t0"])[k]
            for u in (old, v, FREE * x, GAS * x)
        ]
    )
    assert (errors[1] < errors[0]).sum() == 31
    np.testing.assert_allclose(
        np.sqrt((errors**2).mean(1)), [133, 48.51, 48.67, 50.45], atol=0.01
    )
    rates = products["rates.csv"].set_index("pair")
    np.testing.assert_allclose(
        rates.loc[["ag", "mg", "wg", "wm", "eg"], ["slope", "budget"]],
        [
            [1.07227, 0.01922],
            [1.09244, 0.01943],
            [1.08741, 0.01767],
            [1.08825, 0.02199],
            [1.08864, 0.01602],
        ],
        atol=2e-5,
    )
    assert abs(rates.loc["ag", "slope"] - FREE) < 3 * rates.loc["ag", "budget"]
    good = res["mr"]["mask"] & ok
    assert good.sum() == 35
    np.testing.assert_allclose(
        np.linalg.norm(res["mr"]["v"][21] - v[21]), 25.1, atol=0.01
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--audit",
        action="store_true",
        help="repeat all injections and methodological checks",
    )
    ap.add_argument(
        "--write", action="store_true", help="recompute and replace the derived CSVs"
    )
    args = ap.parse_args()
    np.set_printoptions(precision=6, suppress=True)
    d, data, vis = load()
    res = screen(d, data, vis)
    compare(d, data, res)
    backcast(d, res)
    shared_motion(d, res)
    if args.audit or args.write:
        budgets = audit(d, data, vis, res)
    else:
        budgets = {
            row.pair: (row.injection, row.method)
            for row in pd.read_csv("rates.csv").itertuples()
            if np.isfinite(row.injection)
        }
    products = output(d, data, vis, res, budgets)
    checks(d, data, vis, res, products)
    for name, frame in products.items():
        if args.write:
            frame.to_csv(name, index=False, float_format="%.10g", lineterminator="\n")
        else:
            pd.testing.assert_frame_equal(
                frame, pd.read_csv(name), check_dtype=False, atol=2e-6, rtol=1e-7
            )
    print(
        "PASS · 37 visits, 92 positions, 12 pairings, independent prediction and error budget",
        "with full audit"
        if args.audit or args.write
        else "(saved injection and method terms)",
    )


if __name__ == "__main__":
    main()
