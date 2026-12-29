"""Offline numerical replay from the compact measurements, also importable for the figure."""

import numpy as np
from archive import FILE, digest, SEASONS
from calibrate import sensitivity
from search import Search, blind, assess, frequencies
from ground import P, EP, between, template, pred, amplitude, test, decode, alias
from forced import measurement
from profiles import forecast, flex, trial, physics, weak_limits, freeclock, mapcurve
from pixels import spatial, trend
from profiles import coverage25, exact, challenge
from ground import temporal, shorter, late, continued, race
from simultaneous import summarize
from search import BANDS

EXPECTED = "9013024def9d74c9e254c09a1502c75e19552b5d66db2f2c506fa5d5ce79d38c"


def rounded(x, places=3):
    return np.round(x, places).tolist()


def near(v, v0, eps=0.01):
    np.testing.assert_allclose(v, v0, atol=eps, rtol=0)


def spatial_test(ar, s):
    return spatial(
        ar[f"lc{s}"], *(ar[f"{k}{s}"] for k in ("time", "stamp", "xy", "mask"))
    )


def space(ar):
    for s in (4, *SEASONS):
        d = ar[f"lc{s}"]
        result = blind(d)
        print("untargeted", s, len(d), int(d[:, 2].sum()), rounded(result, 4))
        near(
            result[:3:2],
            {
                4: [9.9344, 11.2609],
                31: [9.9242, 11.1616],
                108: [11.36866, 10.01955],
                109: [11.3802, 10.0156],
            }[s],
            0.0002,
        )
        assert int(d[:, 2].sum()) == {4: 1027, 31: 16662, 108: 11658, 109: 11930}[s]
        if s == 4:
            print(
                "2018 published secondary",
                Search(d, [24 / result[0]], nh=1).fit(24 / 11.549)[0],
            )
            continue
        print("instrument", s, rounded(ar[f"stats{s}"]))
        vals = np.array(list(assess(d).values()))
        print(
            "joint period, gain, amplitude, 1/2-day tails",
            rounded(vals[:, [0, 1, 2, 4, 6]], 4),
        )
        a, b = sensitivity([ar[f"c{s}_{j}"] for j in range(20)], Search(d).s)
        print(
            "controls",
            ar[f"ids{s}"][a.max(1) >= 25],
            rounded(a.max(0)),
            "recoveries",
            b.tolist(),
        )
        v, e, h, w = trial(d)
        print(
            "B, block scale, half periods, waveform periods",
            rounded(v, 5),
            rounded(e, 5),
            rounded(h[:, 0], 4),
            rounded(w, 4),
        )
        print("coherent C envelope", rounded(weak_limits(d)))
        fs = frequencies(d)
        print("VSX", round(Search(d, list(fs.values())).fit(1 / 0.0805824)[0], 3))
        ims, px, er = spatial_test(ar, s)
        print("A/B positions and signed signals", rounded(px[:2]), rounded(er[:2]))
        sap = ar[f"sap{s}"]
        print(
            "plain aperture A/B",
            rounded(np.array(list(assess(sap, days=()).values()))[:2, :3]),
        )
        if s == 31:
            near(vals[:, 1], [343.43, 93.68, 4.52])
            near(b[:, :, 2], [[239, 54], [240, 35], [240, 49]], 0)
            near(v[:2], [11.1635, 1.577])
            continue
        j = s - 108
        near(
            vals[:, 0],
            [[10.02045, 11.36980, 7.64443], [10.0125, 11.3781, 7.7121]][j],
            0.0002,
        )
        near(vals[:, 1], [[73.299, 999.960, 4.521], [159.489, 775.462, 2.515]][j])
        counts = vals[:, [4, 6]]
        near(
            counts,
            [[[0, 16], [0, 11], [2629, 3814]], [[8, 91], [0, 10], [7923, 8001]]][j],
            0,
        )
        ok = (counts.max(1) <= 26) & (vals[:, 1] >= 25)
        if s == 108:
            pre = ok
            f0 = 24 / vals[:, 0]
        else:
            assert np.array_equal(
                pre & ok & (abs(24 / vals[:, 0] - f0) < 1 / 23.4514),
                [False, True, False],
            )
        null = [
            exact(Search(d, [f for m, f in fs.items() if m != k]), band)
            for k, band in BANDS.items()
        ]
        print("exact two-day signs", null, "B competitors", rounded(challenge(d)))
        assert null[1] == [(1, 1024), (2, 2048)][j]
        near(v[:2], [[11.3698, 19.513], [11.3781, 4.845]][j])
        near(e[:2], [[0.00674, 1.429], [0.01088, 0.774]][j], 0.001)
        near(px[1, [0, 1, 4]], [[5.348, 5.629, 5.409], [4.526, 4.316, 2.587]][j])
        assert np.max(a[:, 1]) < 55 and np.sum(a.max(1) >= 25) == 1 - j
        for r in (1.5, 2.2, 3.0):
            z, err = trend(*(ar[f"{k}{s}"] for k in ("time", "stamp", "xy", "mask")), r)
            print("within camera", r, rounded(z), rounded(err))
            if r == 2.2:
                near(z, [[6.007, 4.679, 1.328], [3.318, 1.925, 1.393]][j])
                near(err[-1], [0.361, 0.347][j])
        expanded = ar[f"relaxed{s}"]
        extra = np.array(list(assess(expanded, days=()).values()))
        print("Scattered light stress", s, int(expanded[:, 2].sum()), rounded(extra))
        near(extra[1, 0], [11.3574, 11.369][j], 0.001)
        print("20 s period", 24 / frequencies(ar[f"fast{s}"])["B"])
        print(
            "four-day waveform at B vs changing A and at Xu period",
            rounded(flex(d, *P[:2])),
            rounded(flex(d, P[0], 11.35)),
        )
        print("fundamental forecast", rounded(forecast(d), 4))
        if s == 109:
            near(
                forecast(d)[1, [1, 2, 4, 5, 6, 7]],
                [714.450, 746.031, -0.03348, 95.955, 84.345, 88.104],
            )
            near(challenge(d)[1, 1], 704.69)
        block = np.floor((d[:, 0] - d[0, 0]) / 4)
        for m in (d[block == k] for k in np.unique(block)):
            if len(m) > 100:
                print(
                    "four-day scale, amplitude, lag", rounded(forecast(m)[1, [0, 3, 4]])
                )
        c = mapcurve(d)
        print("folded PDC extremes", rounded(c[[c[:, 1].argmin(), c[:, 1].argmax()]]))
    seasons = [ar[f"lc{s}"] for s in (108, 109)]
    print("common periods", [freeclock(seasons, h) for h in (1, 6)])
    print("circular illustration", rounded(physics(), 5))
    near(physics()[[0, 2, 3]], [2.229, 238.028, 62.547])
    print(
        "ratio, lap d, alias",
        P[1] / P[0],
        1 / (24 / P[0] - 24 / P[1]),
        24 / (24 / P[1] + 1),
    )
    _, _, cen, dist = coverage25()
    matched = [c[d <= 0] for c, d in zip(cen, dist)]
    near(matched[0], matched[1], 1e-9)
    assert len(matched[0]) == 4
    nearest = [d[d > 0].min() for d in dist]
    near(nearest, [0.313, 0.567])
    print(
        "2025 common centers, closest omitted (hours)",
        rounded(matched[0]),
        rounded(nearest),
    )


def checks(a, y, fits, full=True):
    out = []
    for s, fit in zip((108, 109), fits):
        answer = test(a, y, fit, s)
        out.append(answer)
        print(
            s,
            "frames, nights, scale, night error, gain, deletion range, null",
            rounded(answer),
        )
        print("rival fractions", rounded(amplitude(a, y, fit, s)))
        if full:
            print(
                "profile shift and C residual",
                rounded(temporal(a, y, s, fit)),
                rounded(shorter(a, y, fit, s)),
            )
            for f in [1, 2, 3]:
                i = a[:, 2] == f
                print("band", f, rounded(test(a[i], y[i], fit, s, False)[:4]))
    diff = out[0][2] - out[1][2]
    err = np.hypot(out[0][3], out[1][3])
    print("change", round(diff, 3), round(err, 3), round(diff / err, 2))
    print("September shape vs October", rounded(test(a, y, fits[0], 109)))
    return np.array(out)


def check_subset(rows, y, a, fits):
    # The two reductions can have different exclusions. Match on the
    # exposure start time before estimating their calibration difference.
    m = measurement(a)
    dist = abs(rows[:, 0, None] - a[None, :, 0])
    dist[:, a[:, 3] > 0] = np.inf
    nearest = dist.argmin(1)
    ok = np.isfinite(y + m[nearest])
    assert len(np.unique(nearest)) == len(rows)
    for s, f in zip((108, 109), fits):
        psf = test(rows[ok], y[ok], f, s, False)
        forced = test(rows[ok], m[nearest][ok], f, s, False)
        print("common frames, PSF and forced", s, rounded(psf[:4]), rounded(forced[:4]))


def independent(ar):
    fits = [template(ar[f"lc{s}"]) for s in (108, 109)]
    a = ar["forced"]
    assert a.shape == (343, 19)
    idx = a[:, 3] == 0
    assert idx.sum() == 175 and len(np.intersect1d(a[idx, 5], a[~idx, 5])) == 168
    v = 1 + a[:, 9] * 10 ** (-0.4 * (a[:, 7] - a[:, 10]))
    assert np.nanmax(abs(v - 10 ** (-0.4 * (a[:, 11] - a[:, 10])))) < 1e-10
    data = [ar[f"lc{s}"] for s in (108, 109)]
    for series in ("sap", "relaxed"):
        result = summarize(a, measurement(a), [ar[f"{series}{s}"] for s in (108, 109)])
        print("alternate pairing", series, rounded(result))
        if series == "relaxed":
            near(result[:8], [41, 23, 19, 12, 0.254, 0.603, 0.428, 47])
    rows, z = ar["fields"], ar["phot"]
    d = np.min(abs(a[idx, 0, None] - rows[None, :, 0]), axis=0)
    assert np.max(d) * 86400 < 0.01
    assert z.shape == (102, 31, 4) and z[:, 0, 3].max() < 0.41
    assert len(np.unique(rows[:, 5])) == 102
    print("PSF frames, target and controls", z.shape)
    print("offset percentiles", rounded(np.percentile(z[:, 0, 3], [10, 50, 90])))
    for loose in (False, True):
        y = decode(rows, z, loose)
        print(
            "moving position, relaxed cuts",
            loose,
            "valid total",
            np.isfinite(y[:, 0]).sum(),
        )
        ans = checks(rows, y[:, 0], fits, not loose)
        if not loose:
            near(
                ans[:, [0, 1, 2, 3, 7]],
                [[47, 22, 28.376, 1.991, 0], [35, 16, 15.206, 2.719, 0]],
            )
            assert np.sum(np.isfinite(y[:, 0])) == 97
            near((ans[0, 2] - ans[1, 2]) / np.hypot(*ans[:, 3]), 3.91)
            costs = race(*data, rows, y[:, 0])
            print("Equal profile comparison, PSF", rounded(costs, 4))
            near(costs[2:4, 2], [0.524, 0.653], 0.001)
            for delta in (-1, 1):
                modified = z.copy()
                modified[:, 0, 0] += rows[:, 7] * delta
                flux = decode(rows, modified)[:, 0]
                result = [
                    test(rows, flux, f, s, False)[2:4] for s, f in zip((108, 109), fits)
                ]
                print("one mag color term stress", delta, rounded(result))
                assert np.max(abs(np.array(result)[:, 0] - ans[:, 2])) < 0.2
            p, *curves = alias(rows, y[:, 0], fits)
            for j, q in enumerate(curves):
                i = np.argmax(q * ((p >= 7.5) & (p <= 7.8)))
                peak = [p[q.argmax()], q.max(), p[i], q[i]]
                print("PSF and short peaks", rounded(peak, 4))
                near(
                    peak,
                    [
                        [11.3636, 0.5858, 7.7078, 0.4569],
                        [11.3636, 0.7331, 7.7093, 0.62],
                        [7.4153, 0.1655, 7.6239, 0.1316],
                    ][j],
                    0.001,
                )
            for remove in (False, True):
                pairs = summarize(rows, y[:, 0], data, remove)
                print("Paired PSF observations", remove, rounded(pairs))
                near(pairs[:4], [23, 17, 13, 9], 0)
                assert pairs[7] == (20 if remove else 15)
            corr = [summarize(rows, series, data)[6] for series in y[:, 1:].T]
            print("Paired field controls, range", rounded([min(corr), max(corr)]))
            # Same photons as the forced test. Test if catalogue sampling
            # alone changes the strength in those histories.
            check_subset(rows, y[:, 0], a, fits)
        for s, fit in zip((108, 109), fits):
            controls = np.array([test(rows, v, fit, s, False) for v in y[:, 1:].T])
            print(
                s,
                "control scales min, max, sd",
                rounded(
                    [controls[:, 2].min(), controls[:, 2].max(), controls[:, 2].std()]
                ),
            )
            assert np.max(abs(controls[:, 2])) < (3 if loose else 1.53)
    for alt, loose in [(False, False), (True, False), (False, True)]:
        y = measurement(a, alt, loose)
        print("forced, second history, loose cuts", alt, loose)
        full = not (alt or loose)
        ans = checks(a, y, fits, full)
        print(
            "simultaneous B only and all",
            rounded(summarize(a, y, data, False)),
            rounded(summarize(a, y, data)),
        )
        if full:
            paired = summarize(a, y, data)
            near(paired[:8], [22, 17, 12, 9, 0.520, 0.492, 0.506, 161])
            for shift in (-3, -1, 1, 3):
                print("shift", shift, rounded(summarize(a, y, data, shift=shift)))
            cost = race(*data, a, y)
            print("equal shape forecasts", rounded(cost, 4))
            near(
                cost[1:4, 1:],
                [[0.0212, -0.001], [0.2063, 0.5434], [0.3196, 0.5964]],
                0.001,
            )
            near(
                ans[:, [0, 1, 2, 3, 7]],
                [[46, 21, 20.61, 1.525, 0], [35, 16, 14.472, 2.336, 0]],
            )
            p, u, v, w = alias(a, y, fits)
            for j, x in enumerate((u, v, w)):
                secondary = np.argmax(x * ((p >= 7.5) & (p <= 7.8)))
                record = [p[x.argmax()], x.max(), p[secondary], x[secondary]]
                near(
                    record,
                    [
                        [11.3606, 0.480, 7.7064, 0.392],
                        [11.3636, 0.739, 7.7078, 0.625],
                        [7.4218, 0.141, 7.5161, 0.086],
                    ][j],
                    0.001,
                )
                print("highest and short-period peaks", rounded(record, 4))
        for h, tail in zip((P[1], 11.36556, 11.3671), (1826, 1285, 1242)):
            answer = test(a, y, fits[1], 110, True, h)
            print("extension", h, rounded(answer))
            if full:
                assert answer[-1] == tail
                if h == P[1]:
                    near(answer[:4], [53, 28, 2.569, 3.398])
        print("phase scan", rounded(temporal(a, y, 110, fits[1])))
        stress = continued(a, y, fits[1])
        print("constant amplitude stress", rounded(stress))
        if full:
            near(stress, [0.853, 0.647, 14.472, 2.569, 3.819, 3])
        best = late(a, y)
        print("exploratory later scan", rounded(best, 4))
        if full:
            near(best[0], [11.8884, 0.2539, 3693])


def main():
    with np.load(FILE, allow_pickle=False) as data:
        assert (
            digest(data) == EXPECTED
        ), "Mismatch in archived measurements or provenance"
        space(data)
        independent(data)
    print(
        "PASS · TESS calibration, detector checks, ground forecasts, aliases and failed extension"
    )


if __name__ == "__main__":
    main()
