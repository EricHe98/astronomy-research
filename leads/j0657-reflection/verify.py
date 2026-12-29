"""Offline replay of MGAB-V1222. Raw spectra and archive photometry are not needed."""

import json
from pathlib import Path

import numpy as np

import alias
from motion import PER, TAIL_SIGMA, emission, phase


def check(x, expected):
    np.testing.assert_allclose(x, expected, rtol=0, atol=1e-6)


def profiles(r):
    rows = []
    for i, entry in enumerate(r["rows"]):
        check(phase(entry["t"]), entry["phase"])
        lines = []
        for name in ("Ha", "Hb", "Hg"):
            p = r[name]["points"][i]
            v, f, e = [np.asarray(p[k]) for k in ("sample_v", "residual", "noise")]
            assert np.all(e > 0) and np.all(np.diff(v) > 0)
            # The archived residual has already lost its fitted quadratic.
            # That component is projected away in every trial, so f is sufficient.
            x = np.vander(v / 1500., 3)
            check(x.T @ (f / e**2), 0)
            lines.append((v, f, e**-2))
        rows.append(dict(entry, lines=lines))
    assert len(rows) == 11 and len(set(r["exp"] for r in rows)) == 11
    assert [len(x["lines"][0][0]) for x in rows] == [43]*4 + [41] + [43]*6
    assert [x["exp"] for x in rows][4] == 326388
    cycles = np.array([(x["t"] - 59276)*1440/PER - .335 for x in rows])
    check(cycles, r["scrutiny"]["cycles"])
    assert np.array_equal(np.floor(cycles), [-22]*2 + [-15]*2 + [-7]*4 + [131]*3)
    return rows


def spectroscopy(r, rows):
    assert TAIL_SIGMA == r["gaussian_truncate_sigma"] == 8
    for line, name in enumerate(("Ha", "Hb", "Hg")):
        fit = emission(rows, line=line)
        for observed, saved in zip(fit["points"], r[name]["points"], strict=True):
            check([observed["peak_logLR"], observed["v_peak"]], [saved["peak_logLR"], saved["v_peak"]])
        for label, values in fit["tests"].items():
            saved = r[name]["tests"][label]
            if label == "reorder":
                assert values["as_good"] == 1 and values["trials"] == 576
                check(values["delta"], saved["delta"])
                continue
            for key in ("K", "gamma", "log_evidence"):
                check(values[key], saved[key])
        tests = fit["tests"]
        lr = tests["all_35"]["log_evidence"][0]
        if line == 2:
            assert lr < 0
            print(name, "no supported emission, log ratio to continuum", round(lr, 2))
        else:
            assert lr > 0
            print(name, "signed locked K in km/s, 2.5/16/50/84/97.5%", np.round(tests["all_35"]["K"], 2))
        if line == 0:
            k = tests["all_35"]["K"][2]
            gap = tests["fold2"]["log_evidence"][0] - tests["all_35"]["log_evidence"][0]
            assert abs(k-236.82) < .01 and abs(gap+39.92) < .01
            check(PER*60*k**3/(2*np.pi*1.3271244e11), r["physics"]["uncorrected_function"])
            for section in ("equal", "skeptical"):
                check(fit["free_phase"][section], r[name]["free_phase"][section])
            print("Long minus short, fixed direction", round(gap, 3))

    # Re-integrate the two physical phase hypotheses AND the unconstrained sine.
    ref = r["scrutiny"]["alias"]["reference"]
    lib = alias.library(rows, 0, 1., False, 35.)
    short, long = [alias.score(rows, lib, fold, r["absorption"]) for fold in (1, 2)]
    for result, saved in ((short, ref["short"]), (long, ref["long"])):
        for key in ("phase_logZ", "K", "gamma", "minus388_locked", "strong_locked"):
            check(result[key], saved[key])
        for key in ("predict_omitted", "omit", "alone", "predict_wings"):
            for name, value in result[key].items():
                check(value, saved[key][name])
        for obs, pred in zip(result["new_night"], saved["new_night"], strict=True):
            check(obs["v"], pred["v"])
    for key in ("locked", "top_hat", "wide_phase", "logZ", "two_strong", "minus388",
                "minus388_no_first", "first_intermittent"):
        delta = short[key] - long[key]
        check(delta, ref["delta"][key])
        print("Short minus long", key, round(delta, 3))
    assert short["minus388_no_first"] < long["minus388_no_first"]
    # Absolute upper speed of a stellar center for a 1.4-solar-mass primary, i = 90 deg.
    m2 = np.array([0., 0.1, 0.2])
    vmax = np.cbrt(2*np.pi*1.3271244e11*1.4**3 / ((1.4+m2)**2 * PER*120))
    check(long["K"][0], 354.56109874)
    assert vmax[2] < long["K"][0] < vmax[1]
    print("6.24 h velocity ceilings for 0, 0.1, 0.2 solar masses in km/s", np.round(vmax, 1))


def red_budget(light):
    """Fit the minimum flux before testing the maximum. Rectangular AB r band."""
    from scipy.constants import c, h, k, parsec
    from scipy.optimize import brentq

    d = 1e3*parsec / light["source"]["parallax"]
    r = light["ZTF"]["411204100011640"]
    nu = np.linspace(c / 700e-9, c / 560e-9, 501)
    faint, bright = 3631e-26 * 10**(-0.4 * (r["mean_mag"] + r["amplitude"]*np.array([1, -1])))

    def flux(t, nu):
        # Mean flux density at Earth per squared solar radius.
        surface = 2 * np.pi * h * nu**3 / c**2 / np.expm1(h * nu / (k * t))
        return (6.957e8 / d)**2 * np.trapezoid(surface, nu) / np.ptp(nu)

    def red(t):
        return flux(t, nu)

    out = []
    for r2, a, ext in [(0.20, 0.90, 0.0), (0.20, 0.90, 0.50), (0.20, 1.05, 0.0),
                       (0.15, 0.90, 0.0), (0.25, 0.90, 0.0)]:
        # All intercepted light thermalizes uniformly on the fully visible day face.
        loss = 10**(-0.4 * ext)
        night = 3100.
        wd = faint / loss - r2**2 * red(night)
        assert wd > 0
        def y(t):
            return r2**2 * (red(t)-red(night)) * loss / (bright-faint)
        day = brentq(lambda t:y(t)-1, night, 1e4)
        def temperature(t1):
            return (night**4 + t1**4 * wd / red(t1) / (2*a*a))**0.25
        t1 = brentq(lambda t:temperature(t)-day, 5000, 1e5)
        out.append([r2,a,ext,t1,np.sqrt(wd / red(t1)),day,y(temperature(10160)),y(temperature(25000.))])
    # Only r set the temperatures. Check the two unused color amplitudes.
    r2, _, _, t1, r1, day = out[0][:6]
    for oid, lo, hi in (("411104100007125", 410, 550), ("411304100017681", 700, 850)):
        band = np.linspace(c / hi * 1e9, c / lo * 1e9, 501)
        wd = r1**2 * flux(t1, band)
        light_ratio = (wd + r2**2 * flux(day, band)) / (wd + r2**2 * flux(night, band))
        assert abs(1250*np.log10(light_ratio) - (25.6 if lo == 410 else 147.5)) < 0.1
        z = light["ZTF"][oid]
        print(z["band"], "predicted and observed mmag", round(1250*np.log10(light_ratio), 1),
              round(1000*z["amplitude"], 1))
    return np.array(out)


def main():
    r = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf8"))
    spectroscopy(r, profiles(r))
    out = red_budget(r["light"])
    np.testing.assert_allclose(out[:, 3], [25981, 24830, 29363, 30898, 22999], rtol=0, atol=1)
    print("R2, a, Ar, T1, R1, Tday, fractions of red swing supplied at 10160 K and 25000 K")
    print(np.round(out, 5))
    print("MGAB-V1222 offline spectral replay and thermal sensitivity passed")


if __name__ == "__main__":
    main()
