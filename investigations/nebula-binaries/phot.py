"""Short-period search in raw Gaia G visits, and the fixed-period test.

The search masks Gaia's six-hour spin harmonics before choosing any peak,
and calibrates itself with sign flips of whole observing groups. A candidate
only counts when independent photometry carries the Gaia waveform in phase,
so `template_test` fixes the period and the phase together.
"""

import numpy as np
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

PMIN, PMAX = 0.1, 20.0


def prepare(visits):
    """(t, relative flux, error) with a linear trend removed, nothing clipped."""
    t, flux, ferr, _mag = np.asarray(visits, float).T
    med = np.median(flux)
    y, e = flux / med - 1, np.hypot(ferr / med, 0.002)
    x = np.column_stack([np.ones(len(t)), (t - t.mean()) / 1000])
    beta, *_ = np.linalg.lstsq(x / e[:, None], y / e, rcond=None)
    return t, y - x @ beta + beta[0] * 0, e  # trend and mean both removed


def groups(t, gap=1.0):
    return np.cumsum(np.r_[0, np.diff(t) > gap])


def periodogram(t, y, e):
    ls = LombScargle(t, y, e)
    f, power = ls.autopower(minimum_frequency=1 / PMAX, maximum_frequency=1 / PMIN,
                            samples_per_peak=5)
    span = float(np.ptp(t)) or 1.0
    masked = np.zeros(len(f), bool)
    for n in range(1, 4):  # 4, 8, 12 cycles a day; 12 is past 1/0.1 for safety
        masked |= np.abs(f - 4 * n) < 5 / span
    return f, power, masked


def harmonics(t, y, e, period, t0=0.0, n_harm=2):
    a = 2 * np.pi * (t - t0) / period
    cols = [np.ones(len(t))]
    for k in range(1, n_harm + 1):
        cols += [np.cos(k * a), np.sin(k * a)]
    x = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(x / e[:, None], y / e, rcond=None)
    resid = y - x @ beta
    return beta, float(np.sum((resid / e) ** 2)), resid


def refine(t, y, e, period):
    span = float(np.ptp(t))
    width = period**2 / span  # one resolution element in period
    fit = minimize_scalar(lambda p: harmonics(t, y, e, p)[1],
                          bounds=(max(PMIN, period - width), period + width),
                          method="bounded", options=dict(xatol=period * 1e-9))
    return float(fit.x)


def search(t, y, e, flips=32, seed=0):
    f, power, masked = periodogram(t, y, e)
    usable = np.where(masked, -np.inf, power)
    j = int(np.argmax(usable))
    period = refine(t, y, e, 1 / f[j])
    beta, chi2, resid = harmonics(t, y, e, period)
    chi0 = float(np.sum(((y - np.average(y, weights=1 / e**2)) / e) ** 2))
    result = dict(period=period, power=float(power[j]), chi2=chi2, chi0=chi0,
                  amp1=float(np.hypot(beta[1], beta[2])),
                  amp2=float(np.hypot(beta[3], beta[4])),
                  beta=[float(z) for z in beta], n=len(t),
                  resid_mad=float(1.4826 * np.median(np.abs(resid - np.median(resid)))))
    if flips:
        grp = groups(t)
        rng = np.random.default_rng(seed)
        null = []
        for _ in range(flips):
            sign = rng.choice([-1.0, 1.0], size=grp.max() + 1)[grp]
            _, p2, m2 = periodogram(t, y * sign, e)
            null.append(float(np.max(np.where(m2, -np.inf, p2))))
        result.update(flip_max=float(np.max(null)),
                      flip_ge=int(sum(z >= result["power"] for z in null)),
                      flips=flips)
    return result


def waveform(t, period, beta, t0=0.0):
    a = 2 * np.pi * (t - t0) / period
    return (beta[1] * np.cos(a) + beta[2] * np.sin(a)
            + beta[3] * np.cos(2 * a) + beta[4] * np.sin(2 * a))


def template_test(t, y, e, period, beta, t0=0.0):
    """Does this series carry the Gaia waveform, in phase? One amplitude.

    Also returns the free-phase fit, so a reviewer can see how much better
    cheated phase does. Promotion uses the fixed-phase amplitude only.
    """
    if len(t) < 12:
        return dict(n=len(t), status="too few points")
    g = waveform(t, period, beta, t0)
    if np.std(g) == 0:
        return dict(n=len(t), status="flat template")
    x = np.column_stack([np.ones(len(t)), g])
    w = 1 / e**2
    cov = np.linalg.inv((x.T * w) @ x)
    coef = cov @ ((x.T * w) @ y)
    resid = y - x @ coef
    # Observing-night groups carry the red noise a formal error won't see.
    grp = groups(t, gap=0.5)
    scores = np.array([((x[grp == b].T * w[grp == b]) @ resid[grp == b])
                       for b in np.unique(grp)])
    if len(scores) > 2:
        cov_g = cov @ scores.T @ scores @ cov * len(scores) / (len(scores) - 1)
        sigma = max(np.sqrt(cov[1, 1]), np.sqrt(max(cov_g[1, 1], 0)))
    else:
        sigma = np.sqrt(cov[1, 1])
    free_beta, free_chi2, _ = harmonics(t, y, e, period, t0=t0, n_harm=1)
    phase_gaia = np.arctan2(-beta[2], beta[1])
    phase_free = np.arctan2(-free_beta[2], free_beta[1])
    offset = (phase_free - phase_gaia) / (2 * np.pi)
    return dict(n=len(t), alpha=float(coef[1]), sigma=float(sigma),
                z=float(coef[1] / sigma) if sigma else 0.0,
                chi2=float(np.sum((resid / e) ** 2)),
                free_amp=float(np.hypot(free_beta[1], free_beta[2])),
                phase_offset=float((offset + 0.5) % 1 - 0.5))
