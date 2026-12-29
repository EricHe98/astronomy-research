"""Cache-free numerical replay. Run from here or the repository root."""

from pathlib import Path
import argparse
import numpy as np
from numpy.testing import assert_allclose as close
import pulse as p
from package import digest
from response import (
    paired,
    pooled,
    years,
    grey,
    controls,
    delay_fit,
    highlow,
    orbital_stress,
    inject,
)
from missions import fit_sw

HERE = Path(__file__).resolve().parent
EXPECTED = "b7ead0877d5c62f43c5eef624660d21cde9aafbf0a2c50d91cc95c19c05adf68"


def read(file):
    with np.load(file, allow_pickle=False) as source:
        return dict(source)


def data():
    a = read(HERE / "series.npz")
    if digest(a) != EXPECTED:
        raise ValueError("Changed evidence arrays")
    return a, np.c_[a["hst"], a["broad"][:, 0]]


def tess(a):
    def take(prefix):
        return {k.split("_")[1]: v for k, v in a.items() if k.startswith(prefix + "_")}

    for star, periods in [("dq", [71.0648]), ("ar", [59.0995, 58.5603, 118.1996])]:
        peaks, n, span = p.search(take(star))
        print(
            star,
            n,
            "blind period(s), amplitude [ppt], power / median",
            np.array(peaks[: len(periods)]),
        )
        close([v[0] for v in peaks[: len(periods)]], periods, atol=0.0002)
        assert peaks[len(periods) - 1][2] > 800
        if star == "dq":
            bins = span * abs(1 / peaks[0][0] - 1 / np.array([71.07, 71.0655]))
            print("DQ Her offsets in resolution elements, frozen vs literature", bins)
            assert bins[0] > 2 and bins[1] < 1
    train, test = take("train"), take("test")
    assert max(train["t"]) < 60519.367071 < min(test["t"])
    m = p.frame(train)
    r = p.frame(test, m["base"])
    assert [len(k["t"]) for k in (train, test, m, r)] == [31979, 40565, 31917, 40516]
    floor, inj = p.train_trials(m)
    print("TESS training floors and trials", floor, inj)
    close(
        inj,
        [
            [0, 1, 1, 0],
            [150, 1095, 29, 609],
            [300, 2047, 167, 1714],
            [600, 2048, 1175, 2045],
            [1200, 2048, 2048, 2048],
        ],
    )
    close(p.transfer(), [0.498, -0.161], atol=0.001)
    out = p.compare(m, r)
    close(out[1, 0], [66.91, 6.51], atol=0.01)
    close(out[1, 1], [27.73, 66.89], atol=0.01)
    close(out[1, 2], [5, 3250])
    close(out[:, 3, 0], [115.94, -72.47], atol=0.01)
    close(out[:, 4, 0], [141.47, 113.79], atol=0.01)
    shared = np.intersect1d(np.floor(p.orbit(m["tb"])), np.floor(p.orbit(r["tb"])))
    assert shared.tolist() == [37282]
    # Preserve bins on each side. Only drop the segment of the shared binary cycle.
    cut = ~np.isin(np.floor(p.orbit(r["tb"])), shared)

    def crop(model, cut):
        b = model["bin"]
        keep = cut[b]
        sub = {}
        for k, v in model.items():
            if k == "base":
                sub[k] = v
            elif len(v) == len(b):
                sub[k] = v[keep]
            else:
                sub[k] = v[cut]
        for k in ["bin", "cycle"]:
            sub[k] = np.unique(sub[k], return_inverse=True)[1]
        return sub

    rr = crop(r, cut)
    print("Without shared cycle 37282 in reserve")
    safer = p.compare(m, rr)
    print("Without shared cycle:", safer[-1])
    close(safer[-1, [0, 1, 3], 0], [62.51, 26.61, -87.35], atol=0.01)
    both = {k: np.r_[train[k], test[k]] for k in train}
    for sample in [train, test, both]:
        p.add_checks(sample, m["base"])
    print(
        "elapsed light delay equivalent km/s",
        2 * np.pi * 299792.458 * p.LIGHT / (p.PORB * p.DAY),
    )


def other(a):
    om = a["om"]
    close(om[:, 1], [492, 509, 556, 1317, 1830])
    assert (om[:3, 7] == 0).all()
    sep = (
        np.hypot(
            (om[3:, 5] - om[3:, 2]) * np.cos(np.deg2rad(om[3:, 3])),
            om[3:, 6] - om[3:, 3],
        )
        * 3600
    )
    print("XMM OM fast vs image offsets [arcsec]", sep)
    close(sep, [11.73, 10.23], atol=0.03)
    assert a["swift"].shape == (3578, 13)
    x, err = fit_sw(a["swift"])
    close([x[2], err[2]], [1.707, 0.635], atol=0.001)


def response(a, d):
    assert d.shape == (13664, 8) and np.all(np.diff(d[:, 0]) > 0)
    result = pooled(d)
    for i, (y, r) in enumerate(zip(years(d), result["years"])):
        print("Campaign", 1992 + i, len(y), r["bins"], "bins")
        assert len(y) == [6982, 6682][i] and r["bins"] == [60, 57][i]
        print(
            "Mean UV, zero order",
            r["light"],
            "broad rate / UV slope",
            r["scale"],
            "r",
            r["r"],
        )
        print(
            "Carriers",
            r["carrier"],
            "±",
            r["carrier_error"],
            "spot factors",
            r["ratio"],
        )
        assert (r["carrier"] / r["carrier_error"] > 6).all()
        print(
            "Low, high [UV level, broad level, UV amplitudes, broad amplitudes]",
            highlow(y),
        )
        print(
            "UV, broadband, difference, spot residual in pp",
            100 * r["coef"],
            "±",
            100 * r["error"],
        )
        print("Quadrature", 100 * r["cross"], "leverage", r["leverage"])
        de = r["deletions"][:, 4:6]
        print(
            "Difference after single deletions [pp]", 100 * de.min(0), 100 * de.max(0)
        )
        assert (de > 0).all()
        print(
            "Year-only tails", (abs(r["flips"]) >= abs(r["flips"][0]) - 1e-10).mean(0)
        )
        for c in [2, -1]:
            delay = delay_fit(y, c)
            print("Delay s, JK, min, max", c, delay)
            close(delay[0], [[1.928, 2.104], [2.035, 2.172]][i][c == -1], atol=0.001)
        luminosity = 4 * np.pi * (1000 / 10.9112 * 3.08568e18) ** 2 * 690.57e-14
        print(
            "UV isotropic scale, continuum and carrier luminosities [erg/s]",
            luminosity * np.r_[1, r["light"][0], r["carrier"][0]],
        )
    print("Combined [pp]", 100 * result["coef"], "JK", 100 * result["error"])
    print(
        "Null counts",
        result["n"],
        result["nflip"],
        "Holm",
        result["holm"],
        "null scatter [pp]",
        100 * result["restricted"],
    )
    close(
        100 * result["coef"],
        [2.387, 1.700, 0.077, 0.085, 2.310, 1.614, -0.120, -0.034],
        atol=0.001,
    )
    close(result["n"], [422, 1740])
    close(result["holm"], [0.00644, 0.01328], atol=0.00001)
    close(result["restricted"], [0.00863, 0.00732], atol=0.00001)
    u, v = years(d)
    forward = paired(v, orient=paired(u)["orient"])
    hits = (abs(forward["flips"]) >= abs(forward["flips"][0]) - 1e-10).sum(0)
    print("1992 template on 1993 [pp]", 100 * forward["coef"][4:6], hits)
    close(hits, [8, 32])

    def check(label, y, **kwargs):
        z = pooled(y, **kwargs)
        print(
            label,
            "contrast, JK [pp]",
            100 * z["coef"][4:6],
            100 * z["error"][4:6],
            "Holm",
            z.get("holm", "not tested"),
        )
        return z

    for kw in [
        dict(width=150),
        dict(width=450),
        dict(orbits=True),
        dict(within=True),
        dict(ind=True),
        dict(rotate=True),
        dict(mask="top"),
        dict(mask="spikes"),
    ]:
        z = check(kw, d, **kw)
        assert np.min(z["coef"][4:6]) > 0.01
        if kw.get("within"):
            close(z["holm"], [0.05817, 0.07074], atol=0.00002)
    for i in [1, 2, 3]:
        v = d.copy()
        v[:, -1] = a["broad"][:, i]
        z = check("zero variant " + str(i), v)
        assert max(abs(z["coef"][4:6] - result["coef"][4:6])) < 0.00031
    for i in [3, 4, 5, 6]:
        v = d.copy()
        v[:, 2] = d[:, i]
        check("spectral col " + str(i), v)
        if i >= 5:
            check("other pixels predict " + str(i), v, predictor=11 - i)
    check("exclude both high leverage", d[~np.isin(d[:, 1], [2, 10])])
    for kw in [{}, {"within": True}, {"orbits": True}]:
        fractions, gain, err, tail = grey(d, **kw)
        print("Grey", kw, fractions, gain, err, tail)
        if not kw:
            close([gain, err, tail], [0.15657, 0.05265, 0.01521], atol=1.0e-5)
    for modes in [1, 2]:
        orbit = np.array([orbital_stress(s, modes) for s in years(d)])
        avg = orbit[:, 0].mean(0)
        print(
            "Orbital terms",
            modes,
            "contrast and error [pp]",
            avg * 100,
            50 * np.linalg.norm(orbit[:, 1], axis=0),
        )
        close(avg, [[0.02565, 0.01696], [0.02441, 0.01903]][modes - 1], atol=1e-5)
    off, sims = controls(d)
    measured = result["coef"][4:6]
    print(
        "Off-frequency scatter, exceedances", off.std(0), (abs(off) >= measured).sum(0)
    )
    close((abs(off) >= measured).sum(0), [0, 0])
    cutoff = np.percentile(abs(sims[0]), 97.5, axis=0)
    print(
        "Rotations, scatter, exceedances, sensitivity threshold",
        sims[0].std(0),
        (abs(sims[0]) >= measured).sum(0),
        cutoff,
    )
    hits = (sims > cutoff).sum(1)
    print("Positive recoveries", hits)
    close(hits, [[102, 93], [102, 93], [2178, 2273], [6529, 6770], [8124, 8169]])

    passed, any_pass, mean, sd = inject(d)
    print(
        "Full refit trials, components and either, mean and scatter",
        passed,
        any_pass,
        mean,
        sd,
    )
    close(passed, [[4, 1], [3, 0], [194, 187]])
    close(any_pass, [5, 3, 237])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--compare",
        type=Path,
        help="Compare products of package.py with the archived arrays.",
    )
    args = parser.parse_args()
    np.set_printoptions(suppress=True, precision=5)
    a, d = data()
    if args.compare:
        rebuilt = read(args.compare)
        assert a.keys() == rebuilt.keys()
        for k in a:
            close(rebuilt[k], a[k], rtol=0, atol=1e-9, err_msg=k)
        print("Re-extraction matched")
    response(a, d)
    tess(a)
    other(a)
    print(
        "PASS: paired color, annual transfer, timing, controls and failed external tests"
    )


if __name__ == "__main__":
    main()
