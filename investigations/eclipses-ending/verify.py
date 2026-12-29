"""Offline numerical replay. Run with --blind for the slow independent Kepler search."""

from pathlib import Path
import argparse
from io import StringIO
import numpy as np
import pandas as pd
import profiles, calibrate, sky, alternatives, spectra, velocities
from compare import TARGET, fixed_tests, output
from blocks import GROUPS, budget, difference, locate
from dynamics import SYSTEMS
from positions import IDS
from injections import trials, stats

ROOT = Path(__file__).resolve().parent
close = np.testing.assert_allclose


def historical(z, blind):
    assert z["mast"].shape == (105, 2)
    assert len(np.unique(z["mast"][:, 0])) == 105
    print(
        "Kepler | KIC, n, period, calendar correction (h/yr), timings, early/late depth proxies"
    )
    for k in SYSTEMS:
        raw = z[f"k{k}"]
        r = z[f"orb{k}"][:, :5]
        b = z[f"bls{k}"]
        if blind:
            result = calibrate.blind(*raw.T)
            close(result, b, rtol=1.0e-6)
        if k == TARGET:
            assert abs(b[0, 0] / 7.9465 - 1) < 0.01
        if k == 6964043:
            assert 5.36 < b[0, 0] < 5.37 and 10.7 < b[1, 0] < 10.8
        coef, points = calibrate.clock(raw, r, SYSTEMS[k][0])
        close(coef, z[f"coef{k}"], atol=1.0e-7)
        early = []
        for lo, hi in [(54900, 55500), (55800, 56400)]:
            for j in [0, 1]:
                deep = []
                for t in r[(r[:, 1] == j) & (r[:, 0] >= lo) & (r[:, 0] <= hi), 0]:
                    c = t + calibrate.shift(t, k, coef)
                    v = raw[np.abs(raw[:, 0] - c) < 0.38, 1]
                    if len(v) > 15:
                        deep.append(-1000 * min(v))
                early.append(np.median(deep))
        print(
            k,
            len(raw),
            round(b[0, 0], 6),
            round(coef[0], 5),
            int(points[:, 5].sum()),
            np.round(early, 1),
        )


def events(z, verbose=False):
    rec = []
    images = {}
    table = []
    for i, (k, s, j, c, d, w, dt, ok, b, x0, y0) in enumerate(z["events"]):
        k, s, j = int(k), int(s), int(j)
        e = z[f"e{i}"]
        x, y = e[:, 0], e[:, 1:]
        r = z[f"orb{k}"]
        ti = r[np.argmin(abs(r[:, 0] - c))]
        close(
            [ti[0] + calibrate.shift(ti[0], k, z[f"coef{k}"]), *ti[1:5]],
            [c, j, b, d, w],
            atol=1.0e-7,
            rtol=0,
        )
        assert bool(ok) == profiles.covered(x, dt, k)
        if k == TARGET and not j and ok:
            rec.append((s, c, b, w, x, y, dt))
            images[c] = (x, z[f"pix{i}"], dt, np.array([x0, y0]))
        if verbose:
            v = profiles.fit(x, y[:, 0], dt, k) if ok else np.full(8, np.nan)
            flag = (
                "gap" if not ok else ("unbounded" if not np.isfinite(v[4]) else "fit")
            )
            print(k, s, j, f"{c:.5f}", flag, v[:6].round(3))
            table.append([k, s, j, c, ok, *v])
    if verbose:
        a = np.array(table)
        for k in SYSTEMS:
            sub = a[a[:, 0] == k]
            print(
                "KIC, all, covered, bounded",
                k,
                len(sub),
                int(sub[:, 4].sum()),
                sum(np.isfinite(sub[:, 9])),
            )
        print("displaced comparison", alternatives.recovery(z).round(3))
    assert len(rec) == 25 and len(z["footprint"]) == 38
    return rec, images


def photometry(z):
    records, img = events(z, True)
    base, ratio, fits = fixed_tests(records)
    close([base, ratio], [1.144, 1.04123], atol=0.00055)
    output(fits)
    rows = []
    for s in sum(GROUPS, ()):
        data = z[f"blank{s}"]
        blanks = [data[data[:, 2] == i] for i in range(28)]
        rows.append(trials([(a[:, 0], a[:, 1], a[0, 3]) for a in blanks], s))
        out = [
            difference(*img[c], *v[0, :2]) for sec, c, w, v, scores in fits if sec == s
        ]
        (dx, dy), rate = locate(np.mean([a for a, _ in out], axis=0), out[0][1])
        print(
            "source pixel offset, missing electrons/s", s, np.round([dx, dy, rate], 3)
        )
        if s >= 81:
            assert np.hypot(dx, dy) < 0.15
    inj = np.concatenate(rows)
    stats(inj)
    found = (
        (inj[:, 7] >= 10)
        & (inj[:, 7] > 3 * inj[:, 10])
        & ((inj[:, 2] == 0) | (abs(inj[:, 5] - inj[:, 3]) < 0.35))
    )
    assert [sum(found & (inj[:, 2] == d)) for d in [0, 10, 23, 50, 72]] == [
        0,
        76,
        212,
        224,
        224,
    ]
    grid, err, alt, common, scale = budget(fits, inj)
    print("windows (width h, depth ppt), scales", np.c_[grid[:, 0], err].round(4))
    print("primary, 5 stresses, scales", alt.round(4), scale.round(4), alt[0] / scale)
    close(np.r_[alt[0], scale], [0.2317, 36.282, 0.068, 8.14], atol=0.002)
    assert np.all(alt[0] / scale > [2, 3])
    assert np.all(grid[-2:, 0, :] < grid[:2, 0, :].min(axis=0))
    for sec, expected in [(81, [33.29, 20.06]), (82, [10.79, 2.8])]:
        q = [f for f in fits if f[0] == sec]
        assert len(q) >= 2
        assert all(r[3][0, 1] < base for r in q)
        a = np.sum([r[4] for r in q], axis=0)
        close(a[1:] - a[0], expected, atol=0.03)
    # Stronger still, align all four windows against the change.
    print(
        "add four window errors coherently",
        alt[0] / np.hypot(err[[0, 1, 3, 4]].sum(axis=0) / 2, common),
    )
    geo = z["orb5731312"]
    costs = np.array(alternatives.physical_rival(records, geo, err[:, 0]))
    print("width model costs, scales and five predictions", costs.round(4))
    close(costs[:, 0], [0.424, 16.847, 16.247, 16.867], atol=0.05)
    for name in ("orb5731312", "revised"):
        print(name, alternatives.sensitivities(z[name]).round(5))
    for dt in (0, -15, 15):
        n, r, g, b, j = alternatives.lightcheck(z["ground"], geo, z["coef5731312"], dt)
        print(
            "ZTF minutes, sampled, baseline, nights, post-TESS, scales, costs, drop-night gain range",
            dt,
            n,
            len(r),
            len(g),
            sum(r[:, 1] > 60555),
            b.round(3),
            np.percentile(j[:, 3] - j[:, 2], [0, 100]).round(2),
        )
        if not dt:
            assert (n, len(r), len(g), sum(r[:, 1] > 60555)) == (24, 23, 11, 0)
            close(b[2:], [5.44, 20.38], atol=0.05)


def gaia(z):
    b = sky.benchmark(z["benchmark"])
    print("HD 9939", b.round(4))
    assert abs(b[0] - 25.20896) < 0.02
    source = pd.read_csv(StringIO(str(z["gaia_source"])), dtype={"source_id": str})
    cat = pd.read_csv(StringIO(str(z["nss_two_body_orbit"])), dtype={"source_id": str})
    print(
        cat[
            [
                "source_id",
                "solution_type",
                "period",
                "inclination",
                "semi_major_axis",
                "flags",
            ]
        ].to_string()
    )
    f = pd.read_csv(StringIO(str(z["controls"])), dtype={"source_id": str})
    assert set(f.source_id).isdisjoint(IDS.values()) and f.source_id.nunique() == 120
    field = np.array([sky.test(z["c" + sid], TARGET) for sid in f.source_id])
    assert np.isfinite(field).all()
    t = sky.test(z["a5731312"], TARGET)
    ii = field[:, 1] >= t[1]
    print(
        "field above target, max fractional, target",
        sum(ii),
        max(field[:, 1] / field[:, 0]),
        t[1] / t[0],
    )
    print(f.source_id[ii].to_list(), field[ii, :3].round(2))
    assert sum(ii) == 4 and field[:, 1].max() > 10000
    assert (field[:, 1] / field[:, 0]).max() < 0.62
    close(t[[1, 4, 10]], [531.464, 0.633, 112.147], atol=0.002)
    for k, sid in IDS.items():
        a = z[f"a{k}"]
        sky.diagnose(a, k)
        r = z[f"orb{k}"].copy()
        r[:, 0] += calibrate.shift(r[:, 0], k, z[f"coef{k}"])
        parallax = source[source.source_id == sid].parallax.iloc[0]
        v = alternatives.astrometric(k, a, z[f"xy{k}"], r, parallax)
        print("astrometry stresses", v.round(4))
        rv = z[f"rv{k}"]
        x = z[f"vel{k}"].sum(axis=1)
        print("RVS", len(rv), "5, 10 km/s, drop flags")
        for floor, cut in [(5, False), (10, False), (5, True)]:
            print(velocities.covariance(rv, x, floor, cut).round(3))
        if np.sum(rv[:, 3]) > 0:
            print("delete worst", alternatives.rv_stress(rv, x).round(3))
        if k == TARGET:
            assert sky.deletions(a, k)[:, 1].min() > 346
            close(velocities.covariance(rv, x)[2:4], [1.130, 0.137], atol=0.002)
            assert v[8] == 12 and v[9] > 480


def lines(z):
    for k, answer in [(8736245, 0.773), (6131659, 0.731), (TARGET, 0.758)]:
        a = z[f"star{k}"]
        data = spectra.unpack(z, k)
        p = spectra.pairs(data)
        x = z["vis_velocity"] if k == TARGET else np.zeros_like(a)
        q, s, arms, jack = spectra.speedtest(a, x, p)
        print(k, "spectroscopic q", q[s.argmax()], arms, jack)
        close(q[s.argmax()], answer, atol=0.002)
    fit, _ = velocities.apotest(a, x)
    close(fit[2], 1.086, atol=0.002)
    for tag, ok in (("early", a[:, 0] < 58800), ("late", a[:, 0] > 58800)):
        sub = spectra.pairs([(f[ok], use[ok]) for f, use in data])
        qs, score, arms_, jack_ = spectra.speedtest(a[ok], x[ok], sub)
        print(tag, "separate templates", qs[score.argmax()], arms_)
    for f in (0.98, 1.02):
        # Perturb the physical velocity amplitude, not the pipeline frame shift.
        # q' follows from (1+1/q') f = 1+1/q.
        print("velocity stress", f, 1 / ((1 + 1 / 0.758) / f - 1))
    m, sel = spectra.results(a, x, z["ccf"], spectra.banks(data), True)
    assert sel.sum() == 11
    assert np.max(abs(m[0, sel, 1] + x[sel, 0] * (1 + 1 / 0.665))) < 12
    v1 = a[:, 1] + m[0, :, 0] - x[:, 1]
    v2 = v1 + m[0, :, 1]
    wilson = -1 / np.polyfit(v1[sel], v2[sel], 1)[0]
    print("two-Gaussian Wilson slope q", wilson)
    close(wilson, 0.792, atol=0.003)
    qhat = spectra.tests(a, x, p)
    assert max(abs(arms - qhat)) < 0.011
    relaxed = q[spectra.speedtest(a, x, z["relaxed"])[1].argmax()]
    close(relaxed, qhat, atol=0.003)
    print("K1, K2 and illustrative masses", spectra.mass_proxy(qhat, fit[2]))
    inj = spectra.inject(a, x, data)
    for strength in [0.13, 0.23]:
        sub = inj[inj[:, 2] == strength]
        miss = abs(sub[:, 3] - sub[:, 1])
        print(
            "injection line strength and |errors|",
            strength,
            np.percentile(miss, [50, 90, 100]),
        )
        assert len(miss) == 16 and max(miss) < 0.042


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--blind", action="store_true")
    args = p.parse_args()
    with np.load(ROOT / "evidence.npz", allow_pickle=False) as z:
        historical(z, args.blind)
        photometry(z)
        gaia(z)
        lines(z)
    print(
        "PASS | shorter and shallower, Gaia absolute-gain gate failed, opposing infrared lines recovered"
    )


if __name__ == "__main__":
    main()
