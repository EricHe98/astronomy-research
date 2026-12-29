import numpy as np

from models import (AlongScan, axis_angle, companion_mass, elements_to_thiele_innes,
                    folded, mass_function, profile_period, search, template_test,
                    thiele_innes_to_elements, waveform)


def test_thiele_innes_roundtrip():
    for inc in (10, 45, 90, 135, 170):
        ti = elements_to_thiele_innes(1.3, inc, 30, 70)
        el = thiele_innes_to_elements(*ti)
        again = elements_to_thiele_innes(el["semi_major_mas"], el["inclination"],
                                         el["omega"], el["node"])
        assert np.allclose(ti, again, atol=1e-9)
        assert abs(el["inclination"] - inc) < 1e-6


def test_blind_orbit_recovery():
    rng = np.random.default_rng(2)
    t = np.sort(rng.uniform(1600, 3600, 140))
    rows = np.c_[t, rng.uniform(0, 360, len(t)), np.sin(t / 58), np.zeros(len(t)),
                 np.full(len(t), 0.1)]
    m = AlongScan(rows)
    rows[:, 3] = (m.base @ [2, -1, 5, -3, 0.8]
                  + m.orbit_cols(900, 0.3, 1.0)
                  @ np.array(elements_to_thiele_innes(0.6, 65, 40, 120))
                  + rng.normal(0, 0.1, len(t)))
    m = AlongScan(rows)
    p, chi = m.scan()
    fit = m.kepler(m.peaks(p, chi, np.ptp(t))[0][0])
    assert abs(fit["period"] / 900 - 1) < 0.05
    assert abs(fit["inclination"] - 65) < 8
    # A deliberately poor grid brackets a narrow well. Linear interpolation
    # of its samples would place both edges too close to the best period.
    profile = profile_period(m, fit, [0.85, 1, 1.15])
    for edge in ("lo", "hi"):
        direct = profile_period(m, fit, [profile[edge] / fit["period"]])
        assert abs((direct["chi2_min"] - profile["chi2_min"]) / profile["scale"] - 1) < .002


def test_alignment_conventions():
    # The mirror ambiguity is real: one geometry, two acute angles.
    assert np.allclose(sorted(axis_angle(30, 150, 30, 60)), [0, 60], atol=1e-6)
    assert np.allclose(sorted(axis_angle(30, 330, 30, 60)), [0, 60], atol=1e-6)
    assert np.allclose(axis_angle(90, 173, 90, 83), [0, 0], atol=1e-6)
    assert folded(153.8) == 26.200000000000003 or abs(folded(153.8) - 26.2) < 1e-9


def test_flux_ratio_raises_mass():
    f = mass_function(1.0, 1.0, 1000)
    masses = [companion_mass(f, 0.6, l) for l in (0, 0.1, 0.3, 1.0)]
    assert masses == sorted(masses) and masses[-1] > 3 * masses[0]
    assert companion_mass(0.0012, 1.0, 0.3, branch="q<l") < 0.3


def test_mass_envelope_branches():
    from analyse import mass_envelope
    row = dict(m1_range=[1.0, 2.0], masses=dict(f_m=[.0002, .0003, .0004]))
    for branch in ("q>l", "q<l"):
        lo, hi = mass_envelope(row, .14, branch)
        dense = [companion_mass(f, m, .14, branch)
                 for f in np.linspace(.0002, .0004, 7) for m in np.linspace(1, 2, 8)]
        assert np.allclose([lo, hi], [min(dense), max(dense)])
        assert hi > companion_mass(.0003, 1, .14, branch)


def test_odd_wave_isolates_alternating_cycles():
    import pandas as pd
    from analyse import tess_test
    rng = np.random.default_rng(21)
    t = np.linspace(0, 27, 900)
    u = np.pi * t / 1.7
    y = 15 * np.sin(2*u) - 20 * np.cos(4*u) + rng.normal(0, .01, len(t))
    d = pd.DataFrame(dict(t_tcb=t, flux=y, c1=t**2, c2=t**3, c3=t**4, sector=80))
    beta = [0, 1, 0, 0, 0, 0, .4, 0, 0]
    for amplitude in (0, 3):
        d["flux"] = y + amplitude * (np.cos(u) + .4 * np.sin(3*u))
        got = tess_test(d, 1.7, beta, odd_only=True)
        assert abs(got["alpha"] - amplitude) < .002


def test_spin_harmonic_mask_and_phase():
    rng = np.random.default_rng(3)
    t = np.sort(rng.uniform(0, 1900, 90))
    e = np.full(len(t), 0.005)
    y = 0.05 * np.cos(2 * np.pi * t / 1.7) + rng.normal(0, 0.005, len(t))
    r = search(t, y, e, flips=0)
    assert abs(r["period"] / 1.7 - 1) < 0.01
    t2 = np.sort(rng.uniform(1900, 3000, 400))
    y2 = waveform(t2, r["period"], r["beta"]) + rng.normal(0, 0.01, len(t2))
    good = template_test(t2, y2, np.full(len(t2), 0.01), r["period"], r["beta"])
    bad = template_test(t2, -y2, np.full(len(t2), 0.01), r["period"], r["beta"])
    assert good["z"] > 4 and bad["z"] < 0


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(name, "ok")
