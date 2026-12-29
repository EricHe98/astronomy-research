"""Retrospective velocity test of the two photometric harmonics.

de Beurs et al. 2023, AJ 166, 136, Table A.4. The trend and eccentric orbit
are nuisance fits. No infrared amplitude, phase or mode geometry is imposed.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from waves import F, P, T0, basis, blank, size

URL = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
       "-source=J/AJ/166/136/table4&-out.all&-out.max=unlimited")
PATH = Path(__file__).with_name("velocities.csv")


def check_archive():
    import requests

    response = requests.get(URL, timeout=60)
    response.raise_for_status()
    rows = []
    for row in csv.reader(response.text.splitlines(), delimiter="\t"):
        if len(row) == 5 and row[0].strip().isdigit():
            rows.append([v.strip() for v in row[1:]])
    with PATH.open(newline="") as f:
        assert len(rows) == 103 and rows == list(csv.reader(f))[1:]


def fit(t, rv, err, group, *, f=F, transit=.17, drift=True, degree=2,
        smear=0., omit=None, modes=True):
    z = t - T0
    keep = np.abs((z + .5*P) % P - .5*P) > transit
    train = keep if omit is None else keep & ~omit
    x = (z - np.mean(z[train])) / 365.25
    sigma = np.hypot(err, 30.)
    levels = np.unique(group)
    assert np.array_equal(np.unique(group[train]), levels)

    def orbit(p):
        # Near edge-on inferior conjunction. Anchor transit phase, not periastron.
        e, w = p[:2]
        if drift:
            e, w = e + p[2]*x, w + p[3]*x
        v0 = np.pi/2 - w
        e0 = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(v0/2))
        mean = e0 - e*np.sin(e0) + 2*np.pi*z/P
        anomaly = mean.copy()
        for _ in range(8):
            anomaly -= (anomaly-e*np.sin(anomaly)-mean)/(1-e*np.cos(anomaly))
        v = np.arctan2(np.sqrt(1-e*e)*np.sin(anomaly), np.cos(anomaly)-e)
        return np.cos(v+w) + e*np.cos(w)

    nuisance = [group == key for key in levels] + [x**k for k in range(1, degree+1)]
    if modes:
        nuisance.extend(basis(t, f=f, dt=smear/86400).T)

    def solve(p):
        design = np.column_stack([orbit(p), *nuisance]) / sigma[:, None]
        beta, _, rank, _ = np.linalg.lstsq(design[train], (rv/sigma)[train], rcond=None)
        assert rank == len(beta)
        return beta, design @ beta - rv/sigma

    start = [.51, np.deg2rad(189.)] + ([0., 0.] if drift else [])
    result = least_squares(lambda p: solve(p)[1][train], start)
    assert result.success
    beta, scaled = solve(result.x)
    return beta[-4:] if modes else None, scaled*sigma, keep


def check():
    rows = np.loadtxt(PATH, dtype=str, skiprows=1, delimiter=",")
    t, rv, err = rows[:, :3].astype(float).T
    group = rows[:, 3]
    assert len(t) == 103 and np.all(np.diff(t) > 0)
    np.testing.assert_array_equal(np.unique(group, return_counts=True)[1], [18, 13, 72])
    year = np.floor((t - 1544.5)/365.25).astype(int)
    t -= 7000  # BJD-2450000 to BJD-2457000
    rms = []
    for modes in (False, True):
        b, residual, keep = fit(t, rv, err, group, modes=modes)
        fold = np.full(len(t), np.nan)
        jack = []
        for k in np.unique(year[keep]):
            omit = year == k
            coeff, residual_out, _ = fit(t, rv, err, group, modes=modes, omit=omit)
            fold[omit] = residual_out[omit]
            if modes:
                jack.append(coeff)
        rms.append([np.mean(x[keep]**2)**.5 for x in (residual, fold)])
    assert keep.sum() == 92 and len(jack) == 15
    offsets, good = blank()
    controls = np.array([fit(t, rv, err, group, f=F+d)[0] for d in offsets[good]])
    ranks = np.sum(size(controls) >= size(b), axis=0)
    np.testing.assert_array_equal(ranks, [107, 165])
    np.testing.assert_allclose(size(np.array(jack)).max(0), [10.522, 7.683], atol=.01)
    print("RV amplitudes, delete-year maxima, nearby ranks", size(b), size(np.array(jack)).max(0), ranks)
    print("RV rms in-sample and omitted years, without / with waves", rms)
    np.testing.assert_allclose(rms, [[37.304, 44.697], [36.998, 46.462]], atol=.01)
    np.testing.assert_allclose(size(b), [6.835, 1.899], atol=.01)
    sensitivity = []
    for variant in (dict(drift=False), dict(degree=4), dict(transit=0.),
                    dict(smear=1800.), dict(f=np.array([162.335, 186.976])*.0864)):
        sensitivity.append(size(fit(t, rv, err, group, **variant)[0]))
    print("RV alternate models", np.array(sensitivity).round(2))
    np.testing.assert_allclose(sensitivity, [[3.54, 3.13], [6.18, 1.78], [4.46, 8.34],
                                             [7.90, 2.31], [8.30, 1.62]], atol=.02)
    era = (t >= 5562.5-7000) & (t < 7388.5-7000)  # 2011 through 2015
    for subset, n, expected in [(era, 46, [3.93, 8.63]),
                                (group == "HIRES", 66, [10.08, 8.87])]:
        v, _, used = fit(t[subset], rv[subset], err[subset], group[subset])
        assert used.sum() == n
        np.testing.assert_allclose(size(v), expected, atol=.02)
        print("Velocity subset, count, amplitudes", used.sum(), size(v))
    # Literal Spitzer frequencies are less precise than the orbit.
    # Move one at a time, without relabelling a scanned peak as a detection.
    peaks = []
    f0 = np.array([162.335, 186.976])  # microHz
    for j, sigma in enumerate([.015, .013]):
        amplitudes = []
        for shift in np.linspace(-3, 3, 241):
            f = (f0 + shift*sigma*np.eye(2)[j]) * .0864
            amplitudes.append(size(fit(t, rv, err, group, f=f)[0])[j])
        peaks.append(max(amplitudes))
    np.testing.assert_allclose(peaks, [19.364, 18.370], atol=.02)
    print("RV single-frequency scan maxima", peaks)


if __name__ == "__main__":
    import sys
    if "--archive" in sys.argv:
        check_archive()
    check()
