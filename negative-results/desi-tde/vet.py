"""Spectral vetting that a window integral can't do.

An active nucleus and a fresh disruption can put the same flux into a wide
H-alpha window. They differ in shape: the nucleus usually shows a sharp
narrow core on a moderately broad base plus luminous forbidden lines, while
a disruption shows very broad, smooth Balmer and helium emission on a blue
continuum with the forbidden lines still weak. This module fits those
shapes, so the choice of leads rests on numbers rather than on my eye alone.
"""
import numpy as np
from scipy.optimize import curve_fit

C = 299792.458


def _gauss(w, amp, cen, sig):
    return amp * np.exp(-0.5 * ((w - cen) / sig) ** 2)


def fit_region(wave, flux, ivar, mask, z, lo, hi, centres, broad=True):
    w = wave / (1 + z)
    m = (w >= lo) & (w <= hi) & (ivar > 0) & (mask == 0)
    if m.sum() < 50:
        return {}
    x, y = w[m], flux[m]
    e = 1 / np.sqrt(ivar[m])
    # Bin to about 4 Angstrom; broad lines don't need every pixel, and the
    # fit gets much better behaved.
    bins = np.arange(lo, hi + 4, 4.0)
    idx = np.digitize(x, bins)
    bx, by, be = [], [], []
    for i in range(1, len(bins)):
        k = idx == i
        if k.sum() >= 2:
            bx.append(np.median(x[k])); by.append(np.median(y[k]))
            be.append(np.median(e[k]) / np.sqrt(k.sum()))
    x, y, e = np.array(bx), np.array(by), np.array(be)
    x0 = np.mean(centres)

    def model(x, a, b, *p):
        out = a + b * (x - x0) / 500
        for j, cen in enumerate(centres):
            out = out + _gauss(x, p[3 * j], cen + p[3 * j + 1], abs(p[3 * j + 2]))
        return out

    p0, lo_b, hi_b = [np.median(y), 0.0], [-np.inf, -np.inf], [np.inf, np.inf]
    for cen in centres:
        near = np.abs(x - cen) < 60
        amp = max(np.max(y[near]) - np.median(y), 0.1) if near.any() else 1.0
        p0 += [amp, 0.0, 60.0 if broad else 4.0]
        lo_b += [0, -60, 15 if broad else 1.5]
        hi_b += [np.inf, 60, 260 if broad else 12]
    try:
        p, cov = curve_fit(model, x, y, p0=p0, sigma=e, bounds=(lo_b, hi_b),
                           maxfev=20000)
    except Exception:
        return {}
    resid = y - model(x, *p)
    out = {"chi2red": float(np.sum((resid / e) ** 2) / max(len(x) - len(p), 1)),
           "cont": float(p[0])}
    for j, cen in enumerate(centres):
        amp, off, sig = p[2 + 3 * j], p[3 + 3 * j], abs(p[4 + 3 * j])
        out[f"amp{j}"] = float(amp)
        out[f"off_kms{j}"] = float(off / cen * C)
        out[f"fwhm_kms{j}"] = float(2.355 * sig / cen * C)
        out[f"flux{j}"] = float(amp * sig * np.sqrt(2 * np.pi))
    return out


def vet(wave, flux, ivar, mask, z):
    out = {}
    ha = fit_region(wave, flux, ivar, mask, z, 6300, 6850, [6563.0])
    out.update({f"ha_{k}": v for k, v in ha.items()})
    he = fit_region(wave, flux, ivar, mask, z, 4400, 5100, [4686.0, 4861.0])
    out.update({f"hehb_{k}": v for k, v in he.items()})
    # Narrow core strength at H-alpha, from the unbinned pixels.
    w = wave / (1 + z)
    for label, (lo, hi) in {"core": (6556, 6570), "wing": (6480, 6530),
                            "oiii_core": (5000, 5014)}.items():
        m = (w >= lo) & (w <= hi) & (ivar > 0) & (mask == 0)
        out[label] = float(np.median(flux[m])) if m.sum() > 3 else np.nan
    if out.get("ha_cont") and np.isfinite(out.get("core", np.nan)):
        out["core_excess"] = out["core"] - out["ha_cont"]
        out["wing_excess"] = out["wing"] - out["ha_cont"]
        # Near one for a smooth very broad line, far above one when a narrow
        # core dominates.
        out["core_wing"] = (out["core_excess"] / out["wing_excess"]
                            if out["wing_excess"] > 0 else np.nan)
    return out
