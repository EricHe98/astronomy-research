"""Retrospective clock, coherent contaminant and model comparisons."""

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar

from measure import EXTRA, F, P, fit, subtract, wave, wrap


def oscillator_residual(d, raw, clean=True):
    t = d[:, 0]
    est, *_, coef, _, _, _ = fit(d, raw=raw, details=True)
    y = d[:, 2 if raw else 1]
    if clean:
        y = y - wave(t, d[:, 3], np.r_[F, EXTRA]) @ coef
    return t, y, est[:2]


def heartbeat(data, raw, clean=True):
    d = np.vstack([data["K" + str(j)] for j in range(18)])
    t, r, _ = oscillator_residual(d, raw, clean)
    x = wrap(t / P) * P
    centers = np.arange(-2.6, 2.61, 0.02)
    template = np.array([np.median(r[abs(x - c) < 0.024]) for c in centers])
    template = gaussian_filter1d(template, 1.6)
    assert np.isfinite(template).all()
    return centers, template


def seasonal_reference(data, raw=False, clean=True):
    """Compare oscillations to the same star's orbital flash on the same channel."""
    centers, template = heartbeat(data, raw, clean)
    rolls = {}
    for i in range(18):
        d = data[f"K{i}"]
        if np.ptp(d[:, 0]) < P:
            continue
        t, y, amplitudes = oscillator_residual(d, raw, clean)
        z = wrap(t / P) * P
        cycle = np.rint(t / P)
        scales = []
        for j in np.unique(cycle):
            q = (cycle == j) & (abs(z) < 1.55)
            x = z[q]
            if min(np.sum((x > 0) & (x < .4)), np.sum((x < 0) & (x > -.4))) < 5:
                continue
            m = np.c_[np.ones(len(x)), x, np.interp(x, centers, template)]
            scales.append(np.linalg.lstsq(m, y[q], rcond=None)[0][2])
        if scales:
            rolls.setdefault(i % 4, []).append((i, np.median(scales), *amplitudes))
    changes = []
    for roll in sorted(rolls):
        early, *_, late = rolls[roll]
        ratios = np.array(late[1:]) / early[1:]
        normalized = ratios[1:] / ratios[0]
        changes.append([early[0], late[0], 100*(ratios[0]-1), *(100*(normalized-1))])
    return np.array(changes)


def pulses(data, raw=False):
    centers, template = heartbeat(data, raw)
    out = []
    for label, z in data.items():
        if not label.startswith("T"):
            continue
        t, y, _ = oscillator_residual(z, raw)
        local = wrap(t / P) * P
        keep = abs(local) < 1.55
        x = local[keep]
        if np.sum(abs(x) < 0.45) < 10:
            continue
        y = y[keep]
        orbit = round(t[keep].mean() / P)

        def rms(shift, x=x, y=y):
            A = np.stack(
                [np.ones_like(x), x, np.interp(x - shift, centers, template)], 1
            )
            beta = np.linalg.lstsq(A, y, rcond=None)[0]
            return np.sqrt(np.mean((y - A @ beta) ** 2))

        best = minimize_scalar(rms, method="bounded", bounds=(-0.7, 0.7))
        assert best.success
        out.append(
            (
                int(label[1:]),
                orbit,
                len(y),
                best.x,
                best.fun,
                rms(0),
                rms(orbit * (41.808235 - P)),
            )
        )
    return np.array(out)


def offgrid(d):
    # Keep the observed window and full residuals. Additional doublets at
    # the same spacing as 90/91 but away from either dominant frequency.
    _est, t, g, x, _y, _c, r, ok, dt = fit(d, details=True)
    R = r[ok]
    q = np.linalg.qr(x[ok])[0]
    offsets = np.r_[np.arange(-22, -4), np.arange(5, 23)] + 0.43
    peaks = []
    for off in offsets:
        H = subtract(t, g, wave(t, dt, F + off / P))[ok]
        Z = H - q @ (q.T @ H)
        beta = np.linalg.lstsq(Z, R, rcond=None)[0]
        peaks.append(np.hypot(beta[::2], beta[1::2]))
    return np.array(peaks)


def compare(t, p, s):
    w = s**-2
    center = np.average(p, weights=w)
    const = np.sum(((p - center) / s) ** 2)
    x = t - np.average(t, weights=w)
    slope = np.sum(w * x * p) / np.sum(w * x * x)
    z = np.sum(((p - center - slope * x) / s) ** 2)
    return np.array([center, const, slope, 1 / np.sqrt(np.sum(w * x * x)), z])


def predict(solution, t, ts):
    """Predict the amplitude ratio and relative phase at the window centers."""
    _, a, b, u, v, f, *response = solution
    z = a + 1j * b + (u + 1j * v) * np.exp(2j * np.pi * f * t / 365.25)
    if response:
        gain, delay = response
        z *= np.where(ts, gain * np.exp(2j * np.pi * delay), 1.0)
    return abs(z), np.angle(z) / (2 * np.pi)


def competing(t, p, a, sp, sa, *, vary_response=True):
    """Relative complex amplitude. Test a steady tide plus one close tone.

    The inverse-variance scores are descriptive. Phase and amplitude from
    one fit are correlated and the response parameters are post hoc.
    """
    from scipy.optimize import least_squares

    t = t / 365.25
    phasor = np.exp(2j * np.pi * p)
    ts = np.arange(len(t)) >= 8

    def resid(x, free):
        z = x[0] + 1j * x[1] + (x[2] + 1j * x[3]) * np.exp(2j * np.pi * x[4] * t)
        if free:
            z *= np.where(ts, x[5] * np.exp(2j * np.pi * x[6]), 1.0)
        return np.r_[(abs(z) - a) / sa, np.angle(z / phasor) / (2 * np.pi * sp)]

    solutions = []
    for free in (False, True) if vary_response else (False,):
        fits = []
        for f in np.arange(-60, 61):
            if f == 0:
                continue
            freq = f * 0.005
            m = np.c_[np.ones(len(t)), np.exp(2j * np.pi * freq * t)]
            h, w = np.linalg.lstsq(m, a * phasor, rcond=None)[0]
            init = [h.real, h.imag, w.real, w.imag, freq] + ([1.0, 0.0] if free else [])
            b = [-np.inf] * 4 + [-0.30] + ([0.1, -0.5] if free else [])
            u = [np.inf] * 4 + [0.30] + ([3.0, 0.5] if free else [])
            fit = least_squares(resid, init, args=(free,), bounds=(b, u), max_nfev=110)
            if fit.success:
                fits.append([2 * fit.cost, *fit.x])
        solutions.append(np.array(min(fits)))
    return solutions


def opposition(d):
    """Post hoc cross-check at the TESS beat minimum, separate from main scores.
    Exclude phase 0.23 to 0.33 from the fit, then compare predictions only there.
    """
    phi = wrap(d[:, 0] / P)
    reserve = (phi >= 0.23) & (phi < 0.33)
    train = d[~reserve]
    est, _, _, _, _, coef, *_ = fit(train, details=True)
    t, y, _, dt, group = d[reserve].T
    h = wave(t, dt, np.r_[F, EXTRA])
    # Fixed phase and sum of the two amplitudes, vary only their ratio.
    old = coef.copy()
    old[:2] *= (1 + est[5]) / (1 + 0.77211)
    old[2:4] *= (1 + 1 / est[5]) / (1 + 1 / 0.77211)
    r = subtract(t, group, np.column_stack([y - h @ coef, y - h @ old]))
    e = (r**2).mean(axis=0)
    z = h[:, :4].copy()
    z = subtract(t, group, z)
    frac = y - h[:, 4:] @ coef[4:]
    local = subtract(t, group, frac)
    basis = z[:, :2]
    # Empirical envelope to first order in the small local phase interval.
    amp = lambda s: (
        np.linalg.norm(np.linalg.lstsq(basis, s, rcond=None)[0]) / sum(est[:2])
    )
    return np.r_[
        len(t),
        est[4:6],
        e,
        e[1] - e[0],
        amp(local),
        amp(z @ coef[:4]),
        amp(z @ old[:4]),
    ]


def color(curves, energy=True, absolute=False):
    # Blackbodies through SVO responses with fixed perturbations. Common total
    # system normalization and distance cancel in the amplitude ratio.
    out = []
    for name in ["Kepler", "TESS"]:
        nm, R = curves[name]
        v = []
        for T in (8500.0, 8800.0):
            x = 1.438776877e7 / (nm * T)
            counts = R / nm ** (5 if energy and name == "TESS" else 4) / np.expm1(x)
            v.append(
                [
                    np.trapezoid(counts, nm),
                    np.trapezoid(counts * x / (-np.expm1(-x)), nm),
                ]
            )
        out.append(v)
    k, t = np.asarray(out)
    g = t / k
    if absolute:
        # Convert perturbed flux to fractional *binary* light, allowing
        # either star to host a mode. Each row contains area, temperature.
        area = np.array([2.20, 2.33])**2
        response = g * ((area @ k[:, 0]) / (area @ t[:, 0]))
        # Burkart et al. modelled emitted flux / cross-section ~9 at h91.
        # At fixed ratio magnitude the extrema over phase are at ±1.
        geo, thermal = response.T
        mixed = np.array([(9*thermal + sign*geo) / (9+sign) for sign in (-1, 1)])
        return response, mixed
    return g[1] / g[0], g.min() / g.max()
