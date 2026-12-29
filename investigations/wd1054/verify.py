"""Cache-free replay of calibration, training locks, predictions and rivals."""

import numpy as np
from numpy.testing import assert_allclose as close

from aliases import KEYS, RIVALS, drift_test, refined, residual_null
from clock import (
    GROUND,
    TAU,
    F,
    block,
    project,
    calibration,
    clean,
    errors,
    harmonic_check,
    phase,
    unit,
    wrap,
)
from ground import LABELS, fit, reduce
from predict import SETS, data, forecast, local, low, score, sector


def benchmark():
    with np.load("bench.npz") as z:
        total = np.zeros((5, 3), int)
        for k in [14, 15, 19]:
            metrics, c = calibration(z[str(k)], 1856 + k)
            print("WD 1856", k, metrics)
            assert abs(metrics[1] - 1.40794) < 0.0001 and metrics[2] > metrics[3]
            total += c
    print("calibration", total)
    assert np.array_equal(
        total[:, :2], [[3, 0], [368, 306], [1358, 1335], [1536, 1536], [0, 0]]
    )
    assert total[-1, 2] == 1536


def spacecraft():
    from astropy.timeseries import LombScargle

    rows = list(map(sector, KEYS))
    train = forecast(rows[:2])
    close(train[:3], [0.33493425, 0.02203705, -10.99746], atol=0.0001)
    for j in [2, 4, 5]:
        modes = local(rows[:j], 4096)
        print(j, "sectors", modes)
        close(
            modes[0, 0],
            {2: 62.35218045, 4: RIVALS[1][0], 5: RIVALS[3][0]}[j],
            atol=1.0e-8,
            rtol=0,
        )
        if j == 2:
            f, _, ph = modes[0]
            residual = [wrap(sector(k, f=f)["ph"] - ph) for k in KEYS[2:]]
            print("Secondary two-sector search misses", residual)
            close(residual, [-.33071, .46751, .20282], atol=.00002)
        if j == 4:
            close(modes[1, 0], RIVALS[2][0], atol=1.0e-8, rtol=0)
    with np.load("checks.npz") as extra:
        for r in rows:
            k = r["k"]
            a = data(k)
            if k in KEYS[:2]:
                t, y, e = clean(a)
                ls = LombScargle(t, y, e, normalization="psd")
                nu = np.arange(0.8, 1.2, 0.0005)
                power = sum(ls.power(m * nu) for m in range(1, 31))
                print("retrospective comb", k, 24 / nu[power.argmax()])
            simple = sector(k, np.column_stack([a[:, 0], a[:, 3:5]]))
            sky = sector(k, np.column_stack([a[:, 0], a[:, 5], extra["skyerr"+str(k)]]))
            t, _, e = clean(a)
            n = sum(map(len, project(t,e)[0]))
            stage = next(s for s, sectors in SETS.items() if k in sectors)
            with np.load(stage+".npz") as source:
                share = source["m"+str(k)][2]
            print("cycle accepted, CROWDSAP target share", n, share)
            assert n == [15528, 14992, 16779, 16492, 15695][KEYS.index(k)]
            close(share, [.46902, .50919, .52960, .51244, .66650][KEYS.index(k)], atol=.00001)
            print(
                k,
                len(clean(a)[0]),
                low(a),
                "amplitude (ppt), error, phase",
                r["amp"] * 1e3,
                r["err"] * 1e3,
                r["ph"],
            )
            print(
                "aperture phase",
                simple["ph"],
                "background S/N",
                sky["amp"] / sky["err"],
            )
            assert abs(wrap(r["ph"] - simple["ph"])) < 0.005
            close(sky["amp"]/sky["err"], [.117, .755, .922, 1.470, .775][KEYS.index(k)], atol=.001)
            if k != 9:
                t, x, y, w, s = extra["fast" + str(k)].T
                np.testing.assert_array_equal(block(t), block(r["t"]))
                c = np.column_stack([x, y])
                print(
                    "20 s phase",
                    phase(w @ c),
                    "amp",
                    np.linalg.norm(w @ c) * 1e3,
                    errors(t, c, w, s).max() * 1e3,
                )
                assert abs(wrap(r["ph"] - phase(w @ c))) < 0.05
            print(
                "64, 66 and twice-fast S/N",
                [
                    round(u["amp"] / u["err"], 2)
                    for u in [sector(k, f=n * F / 65) for n in [64, 66, 130]]
                ],
            )
        t, _, _, flux, _ = extra["gaia"].T
        X = np.column_stack([np.ones(len(t)), unit(F * t)])
        y = 1 - flux / np.median(flux)
        z = np.linalg.lstsq(X, y, rcond=None)[0]
        sig = np.linalg.norm(np.linalg.inv(X.T @ X)[1:, 1:], ord=2) ** 0.5 * np.std(
            y - X @ z
        )
        print("Gaia unclustered", len(t), np.linalg.norm(z[1:]) / sig)
        assert len(t) == len(np.unique(extra["id"])) == 105
        close(np.linalg.norm(z[1:]) / sig, 2.39, atol=.01)
    tests = np.array([score(r, train) for r in rows[2:]])
    print("frozen forecasts", tests)
    close(tests[:, 3], [-0.2114135, -0.320961, -0.336808], atol=1e-5)
    assert np.all(tests[:, 7] == 0) and np.all(tests[:, 5] < -5)
    late = rows[4]
    offsets = []
    for f, ph in RIVALS[1:3]:
        h = sector(100, f=f)
        offsets.append(wrap(h["ph"] - ph))
    close(offsets, [0.452058, -0.009762], atol=0.00001)
    a, b = rows[2:4]
    tau = (late["epoch"] - b["epoch"]) / (b["epoch"] - a["epoch"])
    recent = b["ph"] + tau * wrap(b["ph"] - a["ph"])
    err = np.hypot((1 + tau) * b["err"] / b["amp"], tau * a["err"] / a["amp"]) / TAU
    print(
        "100 alternate residuals",
        offsets,
        "recent-only",
        score(late, (recent, err, late["epoch"], F))[3:5],
    )
    modes, _ = refined(rows)
    print("amplitude-free", modes[:5])
    close(modes[0, :4], [62.34697662, 0.274651, 203.608, 18.429], rtol=0, atol=0.001)
    print(
        "rotated and inflated errors",
        *[residual_null(rows, modes[0], inflate=g) for g in [1.0, 1.5]],
    )
    for k in KEYS:
        small, _ = refined([r for r in rows if r["k"] != k])
        print("omitted", k, small[0, :4])
    return rows


def ground_checks(rows):
    from tenerife import check as check_tenerife
    from aliases import beating, campaigns, joint
    from ground import matched

    with np.load("sinistro.npz") as d:
        assert len(np.unique(d["id"])) == len(d["t"]) == 8036
        assert (
            d["sha"].item()
            == "1d9867477330e1474326f2cfd4485d319221276f15f02a5279c1056b8639400b"
        )
        assert d["sources"][0] == 3549471753507182592
        print("catalogs", np.unique(d["status"], return_counts=True))
        a = reduce(d)
        assert len(a) == 7131
        keep = np.zeros(len(d["id"]), bool)
        keep[a[:, -1].astype(int)] = True
        for name in np.unique(np.char.add(d["day"], d["camera"])):
            valid = np.char.add(d["day"], d["camera"]) == name
            print("camera/date", name, keep[valid].sum(), valid.sum())
        controls = []
        for j in range(1, 9):
            u = reduce(d, j)
            q = [fit(u[u[:, 5] == k]) for k in range(4)]
            controls.extend([r["amp"] / r["err"] for r in q])
        print("field controls, S/N", np.round(np.reshape(controls, (8, 4)), 3))
        assert max(controls) < 2.16
        small = reduce(d, ap=4)
        site = d["site"][a[:, -1].astype(int)]
        camera = d["camera"][a[:, -1].astype(int)]
        cape = [fit(a[(a[:, 5] == k) & (camera == "fa01")])["ph"] for k in (1, 2)]
        print("January and March fa01 only", cape)
        close(cape, [.05818, -.29638], atol=.00001)
        for k in range(4):
            v = a[a[:, 5] == k]
            r = fit(v)
            s = fit(small[small[:, 5] == k])
            print(LABELS[k], r, "4 arcsec", s["ph"])
            assert abs(wrap(s["ph"] - r["ph"])) < 0.006
            assert r["amp"] / r["err"] > 4
            for label in np.unique(site[a[:, 5] == k]):
                segment = a[(a[:, 5] == k) & (site == label)]
                if (
                    len(np.unique(np.floor(segment[:, 0]))) >= 2
                    and len(np.unique(segment[:, 4])) >= 2
                ):
                    print("site", label, fit(segment)["ph"])
            print(
                "drop night range",
                np.ptp(
                    [
                        wrap(fit(v[np.floor(v[:, 0]) != night])["ph"] - r["ph"])
                        for night in np.unique(np.floor(v[:, 0]))
                    ]
                ),
            )
        for f, ph in RIVALS:
            rr = [fit(a[a[:, 5] == j], f) for j in range(4)]
            print(
                "ground residuals",
                f,
                np.round(wrap(np.array([r["ph"] for r in rr]) - ph), 5),
            )
        j, m = [fit(a[a[:, 5] == k]) for k in [1, 2]]
        delta = wrap(m["ph"] - j["ph"])
        sd = np.hypot(j["err"] / j["amp"], m["err"] / m["amp"]) / TAU
        freq = F - delta / (m["t"] - j["t"])
        print(
            "Jan-Mar",
            delta,
            sd,
            "minutes",
            delta * 1440 / F,
            "nearest spacing (s)",
            86400 / freq,
            "error",
            sd / (m["t"] - j["t"]) * 86400 / freq**2,
        )
        close(delta, -0.2840262, atol=0.00001)
        print("Korth phases", [fit(a[a[:, 5] == k], GROUND)["ph"] for k in (1, 2)])
        n, rs, change, jack = matched(a)
        print("matched", n, rs, change, jack)
        assert n == 50
        close([change, jack], [-0.301971, 0.032784], atol=1e-5)
    check_tenerife(a)
    modes, gap = joint(rows, a)
    close([modes[0, 3], gap], [92.029, 77.196], atol=0.01)
    allrows = rows + campaigns(a)
    for inflation in [1.0, 1.5]:
        misses, quant = residual_null(allrows, modes[0], inflate=inflation)
        print("intact clock", inflation, misses, quant)
        assert misses == 0
    drops = [refined(allrows[:i] + allrows[i + 1 :])[0][0, 3] for i in range(9)]
    print("joint losses dropping one campaign", drops)
    close(min(drops), 48.31, atol=0.02)
    duo = beating(allrows)
    print("two sinusoids", duo)
    close(duo[1], 260.33, atol=0.02)
    checks = [harmonic_check(data(k), curve=a) for k in KEYS]
    phases, offsets = map(np.array, zip(*checks))
    contrasts = wrap(offsets[:, 2] - offsets[:, 1])
    print("Removing non-65th TESS structure from LCO, phases and Jan-Mar changes", offsets, contrasts)
    close(contrasts, [-.0882, -.1034, .0273, -.0392, -.0987], atol=.0002)
    delta = wrap(phases[:, 1] - phases[:, 0])
    print("65th wave alone / with 1–130, changes in cycles", phases, delta)
    close(delta, [.00044, .01134, -.00090, -.01190, .00326], atol=.00001)

    best, opposite, prior, miss = drift_test(allrows)
    print("Linear frequency drift, opposite sign, excluding S100, S100 miss", best, opposite, prior, miss)
    close([best[0], opposite[0], prior[0], miss], [281.826, 280.715, 201.342, .49856], atol=.001)
    for mode, expected in [(best, -.01745), (opposite, .03729)]:
        f = F + mode[1] / 1300
        rate = -86400 * 365.25 * 2 * mode[2] / (1300**2 * f**2)
        print("At BJD 2459800, period (s), rate (s/yr)", 86400 / f, rate)
        close(rate, expected, atol=.00002)


if __name__ == "__main__":
    benchmark()
    ground_checks(spacecraft())
    print("PASS · WD 1054−226 · five TESS sectors, four Sinistro campaigns, six MuSCAT2 nights")
