"""Recompute the orbit and its rejection tests from the compact reduction. No network."""

import csv, warnings
from collections import Counter
from pathlib import Path
import numpy as np
from astropy.time import Time
from scipy.ndimage import maximum_filter1d
from scipy.optimize import brentq
from validation import scores, apply, mad, standard
from forecast import TURN, DIST, RATE, REF, PHASE
from imaging import uv
from orbits import fit, fit26, solve, model, xy, alias, speed
from imaging import RB, motion, PEAKS

BASE = Path(__file__).resolve().parent


def read():
    with np.load(BASE / "observations.npz", allow_pickle=False) as h:
        return dict(h)


def wrapped(x):
    return (x + 180) % 360 - 180


def peak(y):
    a = y.mean(0)
    r, j = np.unravel_index(np.argmax(a), a.shape)
    return np.r_[r, j * 0.2, [(b[r, j] - np.median(b)) / mad(b) for b in [a, *y]]]


def benchmarks(o):
    for k in (0, 1):
        t = o["a25"][:10] if k == 0 else o["a25"][10:]
        t = t.ravel() - REF[k]
        for j, r in enumerate(RB):
            v = peak(o[f"ctrl{k}"][j])
            a = o[f"jpl{k}"][j]
            delta = wrapped(
                np.rad2deg(np.arctan2(a[:, 1], a[:, 0])) - motion(r) * t - v[1]
            )
            print(
                k, 706 + j, v.round(2), "URA184 minus peak", round(np.median(delta), 2)
            )
            assert abs(wrapped(v[1] - PEAKS[k, j])) <= 0.21 and min(v[3:]) > 0
        h = o["inject" + str(k)]
        inds = np.arange(36) * 50 + 2
        u = h.mean(axis=1)
        counts = np.sum(
            ((u[:, inds] - np.median(u[0])) / mad(u[0]) >= 5)
            & (h[:, :, inds].min(axis=1) > 0),
            axis=1,
        )
        print("0/2/5/10% trails", counts)
        assert np.array_equal(counts, ([0, 5, 36, 36], [1, 2, 35, 36])[k])

        # Same full annulus and radius grid for both signs.
        def scaled(y):
            y = y.astype("f8")
            z = y.mean(0)
            S = (z - np.median(z, axis=1, keepdims=True)) / mad(
                z, axis=1, keepdims=True
            )
            r, j = np.unravel_index(np.argmax(S), S.shape)
            return np.r_[
                r,
                j * 0.2,
                S[r, j],
                [(v[r, j] - np.median(v[r])) / mad(v[r]) for v in y],
            ]

        a = np.array([scaled(y) for y in o["grid" + str(k)]])
        print(
            "training best",
            np.r_[o["rates"][a[:11, 2].argmax()], a[a[:11, 2].argmax()]].round(2),
            "wrong",
            a[11:, 2].round(2),
        )
        assert np.all(a[:11, 2] > 24) and np.all(a[:11, 3:] > 14)
        assert a[12, 2] < 5
        best = a[:11, 2].argmax()
        g = o["grid" + str(k)][:11].astype(float).mean(1)
        h = (g - np.median(g, axis=-1, keepdims=True)) / mad(g, axis=-1, keepdims=True)
        outside = abs(wrapped(np.arange(1800) * 0.2 - a[best, 1])) > 5
        print(
            "second peak (>5 deg away), same rate and entire grid",
            h[best][:, outside].max(),
            h[:, :, outside].max(),
        )


def blocks(o):
    return [
        {key: o[key][j] for key in ("a", "t", "S", "b")}
        | dict(z=o["ring"][j], rr=o["rr"])
        for j in range(10)
    ]


def astrometry(o, alt=0):
    data = []
    for i, z in enumerate(o["stacks"]):
        k = i // 10
        t = o["a25"][i].mean()
        x, y = fit(z[alt])[:2] * 100
        data.append(
            [
                k,
                t,
                [57.4, 71.8][k] + 896 * (t - REF[k]) + np.rad2deg(x / 56150),
                56150 + y,
                *o["p25"][i],
            ]
        )
    for j, g in enumerate(blocks(o)):
        if apply(g, DIST[2], RATE[2], PHASE[0])[1, 0] < 5:
            continue
        x, y = fit26(o["crops"][j])[:2] * 100
        t = g["a"].mean()
        data.append(
            [
                2,
                t,
                (PHASE[0] + RATE[2] * (t - REF[0]) + np.rad2deg(x / DIST[2])) % 360,
                DIST[2] + y,
                *o["p26"][j],
            ]
        )
    return np.array(data)


def estimate(d, rate=RATE[2], dims=6, s=110.0, floor=90.0):
    p, q, e, c = solve(d, np.full(len(d), s), np.full(len(d), floor), rate, dims)
    n = rate + p[1] / np.diff(REF)[0]
    return np.pad(p, (0, 6 - len(p))), q, n, 360 * 86400 / n, e, c


def matrix(o, d):
    b = blocks(o)
    raw = []
    dyn = []
    for i, n, r in zip(TURN, RATE, DIST):
        p = estimate(d[:16], n)[0]
        a = []
        m = []
        for j, g in enumerate(b):
            a.append(apply(g, r, n, PHASE[0]))
            w = np.zeros((len(g["a"]), 6))
            w[:, 1] = g["a"]
            w[:, 4:] = o["p26"][j]
            u = model(p, n, w)
            correction = wrapped(
                np.rad2deg(np.arctan2(u[:, 1], u[:, 0]))
                - (PHASE[0] + n * (g["a"] - REF[0]))
            )
            m.append(
                apply(g, np.linalg.norm(u, axis=1).mean(), n, PHASE[0] + correction)
            )
        raw.append(a)
        dyn.append(scores(np.sum(m, axis=0)))
    out = np.array(raw)
    return out, np.array([scores(a.sum(0)) for a in out]), np.array(dyn)


def diagnostic(o, d):
    raw, z, dyn = matrix(o, d)
    print("turns / #slices / fixed / A / B / dynamical / free ±3°")
    for i, r, y, m in zip(TURN, raw, z, dyn):
        print(
            i,
            int(r[:, 1, 0].sum()),
            np.round(
                [
                    y[0],
                    scores(r[:5].sum(0))[0],
                    scores(r[5:].sum(0))[0],
                    m[0],
                    np.max(y[np.arange(-30, 31)]),
                ],
                3,
            ),
        )
    assert TURN[z[:, 0].argmax()] == 614
    assert np.allclose(
        z[:, 0], [-1.13, -2.78, 11.59, -0.24, 0.38, -1.43, -0.45], atol=0.012
    )
    assert np.allclose(
        [scores(a.sum(0))[0] for a in np.split(raw[2], 2)], [9.16, 7.31], atol=0.02
    )
    for x, expected in zip((z, dyn, np.vstack([z, dyn])), (3, 42, 6)):
        best = np.nanmax(x, axis=0)
        assert (best >= best[0]).sum() == expected
        print("translated ties or better", int((best >= best[0]).sum()), "/", len(best))
    assert np.isclose(dyn[2, 0], 8.85, atol=0.02)
    for width in (61, 141):
        f = maximum_filter1d(np.nanmax(z, axis=0), width, mode="wrap")
        print("shifted phase scan", width, int(np.sum(f >= f[0])))
    print(
        "jackknife min",
        min(scores(np.delete(raw[2], i, axis=0).sum(0))[0] for i in range(10)),
    )
    for h in [raw[2, :5], raw[2, 5:]]:
        print("other longitudes", np.nanmax(scores(h.sum(0))[51:-50]))
    whole = standard(blocks(o), o["std"])[2]
    print("full ramps", whole)
    assert np.allclose(whole[:3], [-0.391, -0.686, -0.091], atol=0.01)
    print("wrong rates", np.round([np.nanmax(scores(a)) for a in o["slopes"]], 2))
    for k in range(3, 10):
        for suffix in ("", "wide"):
            key = "aux" + str(k) + suffix
            if key not in o:
                continue
            v = o[key]
            s = np.array([scores(a.sum(0)) for a in v])
            y = np.nanmax(s, 0)
            print(
                key,
                s[:, 0].round(2),
                "halves",
                np.round([scores(r)[0] for r in v[2]], 2),
                "tail",
                int((y >= y[0]).sum()),
            )
            if not suffix:
                assert np.isclose(
                    s[2, 0],
                    [0.65, 1.50, 1.33, 1.60, 1.65, 6.56, 4.40][k - 3],
                    atol=0.015,
                )
    return raw, z


def fits_report(d, o):
    for k in (0, 1):
        b = d[d[:, 0] == k]
        a = np.polyfit(b[:, 1] - REF[k], b[:, 2], 1)
        print("2025 angle, local slope", a[::-1].round(4))
        assert abs(a[1] - PHASE[k]) < 0.01
        true = o[f"jpl{k}"][-1]
        t = o["a25"][:10] if k == 0 else o["a25"][10:]
        x = DIST[2] * uv(np.deg2rad(PHASE[0] + (t.ravel() - REF[0]) * RATE[2]))
        delta = (o[f"S{k}"] @ (x - true)[..., None])[..., 0]
        print(
            "JPL median separation arcsec",
            np.median(np.linalg.norm(delta, axis=-1) * 206264.806 / o[f"range{k}"]),
        )
    for data in [d, astrometry(o, 1)]:
        for j in (2, 4, 6):
            p, chi, n, P, e, c = estimate(data, dims=j)
            print(
                j,
                "chi2",
                round(chi, 3),
                "rate",
                round(n, 7),
                "P seconds",
                round(P, 5),
                "e/i",
                round(np.linalg.norm(p[2:4]), 5),
                round(np.rad2deg(np.linalg.norm(p[4:])), 3),
            )
            assert abs(P - 34782.455) < 0.02
    print("fits with one date omitted, conditional on assigned turns")
    for k in range(3):
        print(k, [round(estimate(d[d[:, 0] != k], dims=j)[3], 5) for j in (2, 4, 6)])
    tests = np.array([alias(k, d) for k in range(606, 620)])
    print("counts 606–619, nominal chi2 and 500 km stress", np.round(tests[:, 1:], 2))
    assert tests[:, 1].argmin() == 8 and 16.0 < tests[8, 1] < 19.0
    assert np.min(np.delete(tests[:, 2], 8)) - tests[8, 2] > 170.0
    print(
        "extended counts outside seven, central score",
        np.round(
            [scores(o["ext" + str(i)])[0] for i in [606, 607, 608, 609, 610, 611, 619]],
            2,
        ),
    )
    p, q, n, P, e, c = estimate(d)
    print("reference and differential angle", p[:2], "standard errors", e[:2])
    print("equatorial radius", brentq(lambda r: speed(r)[0] - n, 55000.0, 57000.0))
    print("inclination and eccentricity vectors", p[2:], e[2:])
    for stat, fl in [(110, 90), (220, 180), (500, 500)]:
        p, q, n, P, e, c = estimate(d, s=stat, floor=fl)
        print("working scale s", stat, fl, P / n * e[1] / np.diff(REF)[0])
    return tests


def ephemeris(d):
    # Mean longitude in the ring plane at emission, not an Earth/JWST sky position.
    days = np.array([61500.0, 61600.0, 61700.0])
    q = (days - REF[0]) / np.diff(REF)[0]
    mean = PHASE[0] + (days - REF[0]) * RATE[2]
    for dims in [2, 4, 6]:
        p, _, n, _, _, cov = estimate(d, dims=dims, s=220, floor=180)
        u = mean + p[0] + q * p[1]
        h = np.column_stack([np.ones_like(q), q])
        err = np.sqrt(np.diag(h @ cov[:2, :2] @ h.T))
        print(
            "MJD 61500/61600/61700, fit",
            dims,
            "mean longitude",
            (u % 360).round(3),
            "stress scale",
            err.round(3),
        )
        if dims == 6:
            print("observable fold", n, 360 / n, PHASE[0] + p[0])


def extras(o, d, raw):
    from validation import replay
    from geometry import RAD

    x = replay(o["native"], o["a"])
    print("robust aperture alternative, all / A / B", x.round(3))
    assert np.allclose(x[:, 0], [5.516, 5.765, 2.704], atol=0.01)
    use = raw[2, :, 1, 0] >= 5
    assert use.sum() == 6 and raw[2, :, 1, 0].sum() == 58
    sky = (
        o["sky"][use, 5]
        + (o["S"][use, 5] @ xy(d[16:])[:, :, None])[..., 0] * RAD / o["b"][use, 5, None]
    )
    print("distance traversed relative to stars", np.linalg.norm(sky[0] - sky[-1]))
    assert np.linalg.norm(sky[0] - sky[-1]) > 8.0
    print("interpolated JPL comparison", o["jpl2"])
    # Stress the exact convention of CBET 5593 at its printed UTs.
    CBET = np.array(
        [
            (2.05788, 2.70, -2.74),
            (2.08461, 3.55, -1.34),
            (2.11132, 3.79, 0.31),
            (2.13816, 3.30, 1.87),
            (2.16488, 2.33, 3.18),
            (2.19296, 0.82, 3.89),
            (2.21980, -0.77, 3.87),
            (2.24653, -2.21, 3.20),
            (2.27324, -3.27, 1.96),
            (2.30021, -3.77, 0.39),
        ]
    )
    from scipy.interpolate import CubicSpline

    t = Time(60706 + CBET[:, 0], format="mjd", scale="utc").tdb.mjd
    a = PHASE[0] + (o["a25"][:10].ravel() - REF[0]) * RATE[2]
    pred = (
        (o["S0"] @ uv(np.deg2rad(a))[..., None])[..., 0]
        * DIST[2]
        * RAD
        / o["range0"][:, None]
    )
    y = CubicSpline(o["t25"][:10].ravel(), pred)(t)
    for f in [1.0, np.cos(np.deg2rad(18.264))]:
        delta = (y - CBET[:, 1:] * [f, 1.0]) * 1000
        print(
            "CBET scale",
            f,
            "median mas",
            np.median(np.linalg.norm(delta, axis=1)),
            np.median(np.linalg.norm(delta - delta.mean(0), axis=1)),
        )
    # Test survey chronology, per-campaign influence and astrometric residuals.
    for j in [0, 1, 2]:
        b = d[d[:, 0] == j]
        p = estimate(d)[0]
        e = model(p, RATE[2], b) - xy(b)
        print("epoch", j, "coordinate rms km", np.sqrt((e**2).mean(axis=0)).round(2))
    ephemeris(d)


def ledger(o, d, raw):
    import io

    s = io.StringIO()
    w = csv.writer(s, lineterminator="\n")
    w.writerow(
        [
            "product",
            "tdb_received_mjd",
            "tdb_emitted_mjd",
            "longitude_deg",
            "projected_equatorial_radius_km",
            "east_arcsec",
            "north_arcsec",
            "sigma_individual_km",
            "sigma_session_km",
        ]
    )
    with (BASE / "products.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["use"] in ("training", "reserve")]
    js = list(range(16)) + list(16 + np.flatnonzero(raw[2, :, 1, 0] >= 5))
    for j, (k, a, L, r, _, _) in zip(js, d):
        k = int(k)
        if k == 2:
            t = o["t"][j - 16]
            S = o["S"][j - 16]
            b = o["b"][j - 16]
        else:
            t = o["t25"][j]
            ix = slice(j % 10 * 10, j % 10 * 10 + 10)
            S = o["S" + str(k)][ix]
            b = o["range" + str(k)][ix]
        pos = S.mean(axis=0) @ uv(np.deg2rad(L)) * r * 206264.806247 / b.mean()
        w.writerow(
            [
                rows[j]["product"],
                f"{t.mean():.9f}",
                f"{a:.9f}",
                f"{L%360:.5f}",
                f"{r:.1f}",
                f"{pos[0]:.5f}",
                f"{pos[1]:.5f}",
                110,
                90,
            ]
        )
    return s.getvalue()


def robustness(o, d, z):
    # Secondary checks only. None can promote a failed fixed-position score.
    orig = estimate(d)[3]
    last = d[16:]
    print("2026 in-visit slope", np.polyfit(last[:, 1] - 61321, last[:, 2], 1)[0])
    print("projected radii min/median/max", np.percentile(d[:, 3], [0, 50, 100]))
    costs = [estimate(d[:16], n)[1] for n in RATE]
    print("2025 only, six-parameter scores", np.round(costs, 2))
    assert 9.9 < costs[2] < 10.2 and 9.4 < costs[3] < 9.7
    for m in [-1, 1]:
        delayed = d.copy()
        delayed[16:, 1] += m * 10.74 / 86400
        delta = estimate(delayed)[3] - orig
        print("one full frame timing stress, change in seconds", delta)
        assert abs(delta) < 0.008
    for i in (0, 4):
        p, q, n, P, e, c = estimate(d, rate=RATE[i], s=500, floor=500)
        print(
            "release bounds on nearest even aliases", TURN[i], round(q, 2), p.round(4)
        )
        assert q > 160
    print(
        "peak longitude step, other maximum away by >5 degrees",
        np.nanargmax(z[2]),
        np.nanmax(z[2, 51:-50]),
    )
    assert np.nanargmax(z[2]) == 1 and np.nanmax(z[2, 51:-50]) < 2.8
    for dr in [-500, -350, -175, 0, 175, 350, 500]:
        y = scores(sum(apply(a, DIST[2] + dr, RATE[2], PHASE[0]) for a in blocks(o)))
        print(
            "radial offset (km), peak step and height",
            dr,
            np.nanargmax(y),
            round(np.nanmax(y), 2),
        )
        assert np.nanargmax(y) in [1, 2]
    t = 61321.11
    S = np.array(
        [
            [np.interp(t, o["t"].ravel(), o["S"][..., i, j].ravel()) for j in range(2)]
            for i in range(2)
        ]
    )
    b = np.interp(t, o["t"].ravel(), o["b"].ravel())
    th = np.deg2rad((t - b / 299792.458 / 86400 - REF[0]) * RATE[2] + PHASE[0])
    err = np.linalg.norm(o["jpl2"] - S @ uv(th) * DIST[2] * 206264.806247 / b)
    print("JPL separation October 2026 (arcsec)", err)
    assert abs(err - 5.153) < 0.002


def report():
    o = read()
    with (BASE / "products.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(set(r["product"] for r in rows)) == len(rows) == 318
    print(Counter(r["use"] for r in rows))
    benchmarks(o)
    d = astrometry(o)
    assert d.shape == (22, 6)
    raw, z = diagnostic(o, d)
    extras(o, d, raw)
    robustness(o, d, z)
    assert (BASE / "astrometry.csv").read_text() == ledger(o, d, raw)
    fits_report(d, o)
    print(
        "Verified the 614-turn prediction, both module recoveries, alternatives and auxiliary visits."
    )


if __name__ == "__main__":
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="All-NaN slice encountered|Mean of empty slice"
        )
        report()
