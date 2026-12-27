"""Injections on real cadences, for both halves of the search.

Astrometric injections ask when a blind refit recovers period and
inclination, including periods longer than the DR4 baseline. Photometric
ones ask the same of irradiated sinusoids and narrow eclipses, since a
sinusoidal statistic is weakest exactly where eclipses live.
"""

import numpy as np

from orbit import AlongScan, elements_to_thiele_innes
from phot import search


def astrometric(cadences, trials=24, seed=42):
    rng = np.random.default_rng(seed)
    rows_out = []
    for period in (300.0, 800.0, 1800.0, 3000.0, 6000.0):
        for amp in (0.2, 0.5, 1.5):
            hit = inc_ok = total = 0
            scores = []
            for k in range(trials):
                rows = np.array(cadences[k % len(cadences)], float)[:, :5].copy()
                m = AlongScan(rows)
                inc = float(np.degrees(np.arccos(rng.uniform(-1, 1))))
                ti = elements_to_thiele_innes(amp, inc, rng.uniform(0, 360),
                                             rng.uniform(0, 180))
                y = (m.base @ [1.0, -0.5, 2.0, -1.0, 0.7]
                     + m.orbit_cols(period, rng.uniform(0, 0.5),
                                    rng.uniform(0, 2 * np.pi)) @ np.array(ti)
                     + rng.normal(0, 1, len(rows)) * rows[:, 4])
                rows[:, 3] = y
                fit_m = AlongScan(rows)
                p, chi = fit_m.scan()
                best, _ = fit_m.peaks(p, chi, np.ptp(fit_m.t))
                fit = fit_m.kepler(best[0])
                total += 1
                scores.append(fit["score"])
                if abs(fit["period"] / period - 1) < 0.10:
                    hit += 1
                    if abs(min(fit["inclination"], 180 - fit["inclination"])
                           - min(inc, 180 - inc)) < 15:
                        inc_ok += 1
            rows_out.append(dict(period=period, amp_mas=amp, trials=total,
                                 period_recovered=hit, inclination_recovered=inc_ok,
                                 score_median=float(np.median(scores))))
    # Null: no orbit at all, same cadences and errors.
    null = []
    for k in range(60):
        rows = np.array(cadences[k % len(cadences)], float)[:, :5].copy()
        m = AlongScan(rows)
        rows[:, 3] = (m.base @ [1.0, -0.5, 2.0, -1.0, 0.7]
                      + rng.normal(0, 1, len(rows)) * rows[:, 4])
        fit_m = AlongScan(rows)
        p, chi = fit_m.scan()
        best, _ = fit_m.peaks(p, chi, np.ptp(fit_m.t))
        null.append(fit_m.kepler(best[0])["score"])
    return rows_out, dict(trials=len(null), score_max=float(np.max(null)),
                          score_95=float(np.percentile(null, 95)))


def photometric(series, trials=16, seed=43):
    """series: list of (t, y, e) real cadences; signals replace the flux."""
    rng = np.random.default_rng(seed)
    out = []
    for kind in ("sinusoid", "eclipse"):
        for period in (0.3, 1.0, 3.0, 10.0):
            for amp in (0.02, 0.05, 0.15):
                hit = nominated = 0
                for k in range(trials):
                    t, _y, e = series[k % len(series)]
                    phase = rng.uniform(0, 1)
                    u = ((t / period) + phase) % 1
                    if kind == "sinusoid":
                        y = amp * np.cos(2 * np.pi * u)
                    else:
                        y = np.where(np.minimum(u, 1 - u) < 0.03, -amp, 0.0)
                    y = y + rng.normal(0, 1, len(t)) * e
                    r = search(t, y, e, flips=0)
                    if abs(r["period"] / period - 1) < 0.01 or abs(r["period"] / (period / 2) - 1) < 0.01:
                        hit += 1
                    if r["power"] >= 0.20:
                        nominated += 1
                out.append(dict(kind=kind, period=period, amp=amp, trials=trials,
                                period_recovered=hit, power_over_threshold=nominated))
    return out
