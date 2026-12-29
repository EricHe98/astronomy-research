"""No network or archive cache. Read frozen arrays, recalculate, never replace references."""

import argparse
import csv
import io
from pathlib import Path

import measure as m
import numpy as np
import timing
from sectors import LINE, H, series, solve


def near(a, b, tol):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def check_gaia(z, full):
    t, f = timing.observations(z, timing.STAR)
    y = np.nanmean(f, axis=1)
    assert len(y) == 62 and len(np.unique(timing.groups(t))) == 31
    scores = timing.score(t, y)
    near(scores, [0.03349, 0.07827, 0.07979, 0.20286, 0.02722, 0.0366], 0.00002)
    print("Gaia six-clock gains, tangent", scores, timing.fit(t, y, LINE)[0])
    for block in [False, True]:
        a = timing.null(t, y, block=block)
        print(
            "Gaia block",
            block,
            "4096 six-clock exceedances bridge/printed",
            [(a.max(1) >= scores[j]).sum() for j in (0, 3)],
        )
    test = timing.inject(z)
    assert test["nstar"] == 24
    near(test["correct"], [544, 2795, 3072], 0)
    print("Injection", test)

    # The auxiliary within-visit test discards each visit's level.
    def delta(a):
        return (a - np.nanmean(a, axis=1, keepdims=True))[np.isfinite(t)]

    v = delta((1 + f) / (1 + np.nanmean(f, axis=1, keepdims=True)))
    for key, c in timing.clocks().items():
        x = delta(
            np.concatenate(
                [timing.trig(timing.phase(t, c) - n * timing.orbit(t)) for n in [0, 1]], axis=2
            )
        )
        print(key, "within", 1 - timing.regress(x, v)[1] / (v @ v))
    if full:
        af = timing.observations(z, timing.BENCH)
        for method in [False, True]:
            slow, peaks = timing.blind(*af, relative=method)
            print("AR Sco", method, slow, peaks)
            if method:
                near(peaks[0][1], 2 / 0.001368045832, 1 / np.ptp(af[0][np.isfinite(af[0])]))


def archive(a):
    f = io.StringIO()
    wr = csv.writer(f, lineterminator="\n")
    wr.writerow(
        [
            "source",
            "period",
            "N",
            "unit",
            "spin",
            "spin_SE",
            "beat",
            "beat_SE",
            "spin_peak_cycles",
            "beat_peak_cycles",
            "ratio",
            "ratio_scale",
            "beat_alt_reduction", "spin_minus_2orb", "spin_minus_2orb_SE",
            "spin_minus_2orb_peak_cycles", "spin_plus_orb", "spin_plus_orb_SE",
            "spin_plus_orb_peak_cycles", "twice_beat", "twice_beat_SE", "twice_beat_peak_cycles",
            "mean_g", "neighbor_mean_g",
        ]
    )

    def add(src, key, n, unit, v, e, ratio="", scale="", alt="", sample=None, means=("", "")):
        if unit == "e/s":
            harmonic = m.harmonic(*series(tess, key))
            near(harmonic[:2], {67:[1.766,.387],94:[3.204,.430],104:[1.291,.098]}[key],.001)
        else:
            harmonic = m.harmonic(sample["t"], sample["f"], 90, sample)
        nums = [v[0], e[0], v[1], e[1], v[4], v[5], ratio, scale, alt,
                v[2], e[2], v[6], v[3], e[3], v[7], *harmonic, *means]
        wr.writerow([src, key, n, unit] + ["" if x == "" else f"{x:.6f}" for x in nums])

    tess, gd = a
    ratios, scales = [], []
    for s, n, v, e, fl, h, r in m.tess_rows(tess):
        ratios.append(v[8])
        scales.append(fl)
        add("TESS", s, n, "e/s", v, e, v[8], fl)
        print(s, "TESS, day SE", v, e, "ratio scale, halves, variants", fl, h, r)
        near(v[8], {67: 0.17972, 94: 1.12842, 104: 0.35332}[s], 0.00008)
        near(fl, {67: 0.07281, 94: 0.14844, 104: 0.09748}[s], 0.00008)
        for tag in ["curve", "neighbor", "sub"]:
            p = m.asn(gd, tag, np.mean(m.window(tess, s)))
            b, k = m.gfit(p)
            add(tag + " g", f"S{s} +/-60d", len(p), "mJy", m.features(b), m.error(b, k), sample=p)
    near(ratios[1] - np.array(ratios[::2]), [.949, .775], .001)
    near(np.hypot(scales[1], scales[::2]), [.165, .178], .001)
    annual, corr = m.seasonal(gd)
    near(corr, [.889, .900, -.144], .001)
    print("g annual flux, spin, beat, neighbor and fractional beat", annual, corr)
    for band, yr, n, v, e, w in m.history(gd):
        means = annual[yr-2018,[1,4]] if band=="g" and yr>=2018 else ("","")
        add("ASAS-SN " + band, yr, n, "mJy", v, e, alt=w[1],
            sample=m.annual(gd,"curve",band,yr), means=means)
    return f.getvalue()


def report(tess, gd, detail):
    fits = []
    for s in [13, 27, *m.GOOD]:
        t, y, d = series(tess, s)
        assert np.all(np.diff(t) > 0)
        print(
            s,
            "quality, used, raw, digest",
            len(tess[f"t{s}"]),
            len(t),
            tess[f"m{s}"][2],
            tess[f"m{s}"][1],
        )
        b, c, g, r = solve(t, y, d)
        print(
            "Fractional improvement × N, same nuisance fit",
            np.array(
                [
                    solve(t, y, d, clk, hs=(0, 1), errors=False)[1]
                    for clk in timing.clocks().values()
                ]
            )
            * len(y)
            / (g + r),
        )
        if s not in m.GOOD:
            continue
        fits.append(b)
        daily = m.short_power(t, y, d)
        near(daily, {67: [19,.341,.039], 94: [20,1.109,.062], 104: [22,.386,.029]}[s], .001)
        variants = [m.short_power(t, y, d, h, k)[1] for h in (12, 24, 48) for k in (0, .5)]
        limits = (min(variants), max(variants))
        near(limits, {67:[.273,.434], 94:[1.064,1.136], 104:[.374,.422]}[s], .001)
        print(s, "free daily phase N, beat/spin RMS, deletion SE, window range", daily, limits)
        if detail:
            print("spin and beat alias profiles", *[m.aliases(t, y, d, h) for h in [0, 1]])
            print(
                "day signs, weak-beat transfer",
                m.randomize(t, *m.design(t, y, d)),
                m.transfer(t, y, d),
            )
            print("map centres, errors, shift SE", m.imfit(tess, s)[1:])
    phase, variants, scores = m.symmetry(tess)
    near(phase, [-.2005, .0341], .0001)
    near(variants, [-.205, -.193, -.202, -.204, -.202], .001)
    near(scores, [87.581, .335], .001)
    print("S104 phase closure, halves/PDC/FFIs, 2f and mirror scores", phase, variants, scores)
    limit, bound, se, halves, alternate = m.delay_limit(tess)
    near([limit,*bound,*se,*halves,alternate],
         [7.738,20.674,1.769,2.393,.319,24.323,16.625,20.682],.001)
    print("S94 available delay, required delay / excess amplitude, SE, halves, richer fit",
          limit, bound, se, halves, alternate)
    scores = [m.echo_challenge(tess,limit,n) for n in (8,12,24)]
    near(scores, [[9,8,125.57],[9,8,120.38],[9,7,106.64]],.1)
    print("Echo constraint, blocks / free phase wins / held-out loss difference",scores)
    aliases, cross = m.cadence_test(tess)
    near(aliases, [[529.1126,87.713,529.1066,12.140],[190.8504,86.273,190.9414,2.790]],.001)
    near(cross, [[1.667,1.883,.009,.213,.386],[.597,.129,-.459,-.722,.140]],.001)
    print("S104 SAP and FFI local alias peaks, predicted/observed amplitude, phase offset, residual/SE",
          aliases,cross)
    print("two-wave timing sensitivity", m.timing_leverage(fits))
    print("Annual baseline coherence", m.long_test(gd))
    t, y, d = series(tess, 94)
    fundamental = 1 / H[1] - 1 / timing.ORB
    # Resolve injected Fourier coefficients with the actual gaps and finite exposures.
    truth = np.array([1.0, 0.2, -0.3, 0.4, 0.1, 0.05, 0.0, 0.1])
    x = m.matrix(t, H, d)
    near(solve(t, x @ truth, d, errors=False)[0], truth, 1.0e-9)
    near(timing.DAY / fundamental, 326.584866, 0.00001)
    print("beat period (s)", timing.DAY / fundamental)
    central, pool, tests = m.ground_test(tess, gd)
    v = m.features(central[1][0])
    near(v[[0, 1, 5]], [0.0377, 0.0935, 0.3194], 0.0001)
    near(tests[0][0], [1.8351, 0.0800, 0.0774], 0.0001)
    near(tests[0][1][-1], .01650, .0001)
    near([[v[2], e[2]] for v, e in tests[1:]], [[.0856,.0174],[.0572,.0238]], .0001)
    print(
        "ground projected ratio, projected flux, absolute flux contrasts vs pooled, 2023, 2026",
        tests,
    )
    a = m.asn(gd, "curve", np.mean(m.window(tess, 94)))
    assert len(a) == 260 and np.sum(a["f"] < 0) == 18
    signs = m.randomize(a["t"], *m.design(a["t"], a["f"], 90, a))
    assert signs[2][1] == 0
    near(m.imfit(tess, 94)[1], [[5.4415, 5.7771], [5.5276, 5.7812]], 0.0001)
    print("ground daily signs", signs)
    if not detail:
        return
    for tag, days, veto in [
        ("curve", 3, -1),
        ("curve", 7, -1),
        ("curve", 14, -1),
        ("curve", 1, 0x617),
        ("curve", 1, 0),
        ("sub", 1, -1),
        ("neighbor", 1, -1),
    ]:
        f, pool, tests = m.ground_test(tess, gd, tag, days, veto)
        print(
            tag,
            days,
            veto,
            "2025, error, pooled contrast",
            m.features(f[1][0]),
            m.error(*f[1]),
            tests[0],
        )
    for d in [7, 14]:
        print("sign block", d, m.randomize(a["t"], *m.design(a["t"], a["f"], 90, a), days=d))
    alias = m.aliases(a["t"], a["f"], 90, 1, a)
    near([alias[0,1], alias[1,3]], [44.152, 5.052], .001)
    print("ground alias", alias)
    print("expanded sidebands", m.features(m.extra(a["t"], a["f"], 90, a)))
    for duration in (75, 90, 105):
        print("exposure", duration, m.features(m.gfit(a, dt=duration)[0]))
    for cam in np.unique(a["cam"]):
        print("without", cam, m.features(m.gfit(a[a["cam"] != cam])[0]))
        b, k = m.gfit(a[a["cam"] == cam])
        print("camera", cam, m.features(b), m.error(b, k))
    for s in m.GOOD:
        mid = np.mean(m.window(tess, s))
        for h in [np.ptp(m.window(tess, s)) / 2, 60]:
            p = m.asn(gd, "curve", mid, h)
            if h == 60:
                p["cam"] = [str(q[:2]) + str(int(t)) for q, t in zip(p["cam"], p["t"])]
            b, k = m.gfit(p)
            print(s, "exact overlap or night offsets", h, len(p), m.features(b), m.error(b, k))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--blind", action="store_true")
    parser.add_argument("--table", type=Path)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    np.set_printoptions(precision=6, suppress=True)
    a, b, c = [dict(np.load(f + ".npz", allow_pickle=False)) for f in ["gaia", "tess", "ground"]]
    for tag, n in [("curve", 6065), ("sub", 5455), ("neighbor", 6125)]:
        assert len(c[tag]) == n and len(np.unique(c[tag]["t"])) == n
    import xmm

    simultaneous = xmm.check()
    check_gaia(a, args.blind)
    if args.blind:
        from astropy.timeseries import LombScargle

        t, y = b["t104"], b["y104"]
        ok = abs(y - np.median(y)) < 9 * np.median(abs(y - np.median(y)))
        freq, power = LombScargle(t[ok], y[ok]).autopower(
            minimum_frequency=0.5, maximum_frequency=360, samples_per_peak=6
        )
        best = freq[np.argmax(np.where(freq > 100, power, 0))]
        print("S104 strongest 100–360 per day", best)
        near(best, 270.50269, 0.0001)
    txt = archive((b, c))
    if args.table:
        if args.table.exists():
            raise FileExistsError(args.table)
        args.table.write_bytes(txt.encode())
    assert Path("ledger.csv").read_text(encoding="utf8") == txt
    report(b, c, args.details)
    if args.figure:
        if args.figure.exists():
            raise FileExistsError(args.figure)
        from chart import chart

        chart(b, c, args.figure, simultaneous)
    print("PASS · Gaia forecasts, all five TESS sectors, ground test, annual ledger and two XMM observations")


if __name__ == "__main__":
    main()
