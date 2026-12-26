"""Pixel-level measurements shared by calibration, the hunt, and the checks.

Everything here works in the rest frame of the catalogued redshift and
against a local linear continuum, so a galaxy's overall colour can't fake a
broad line. The code divides wavelengths by 1+z but leaves the observed flux
density alone, so an integrated pixel line flux comes out smaller than the
observed line flux by a factor of 1+z. Errors scale the same way, which is
why signal-to-noise ratios, scores and ratios at one redshift don't move.
Absolute pixel fluxes shouldn't be compared across redshift, or with
FastSpecFit fluxes, without restoring that factor. JOURNAL.md spells out
the consequence, and the pixel H-alpha and H-beta fluxes carry a
``_pixel_flux`` suffix so they can't overwrite the FastSpecFit columns of
the same name when a caller merges the two dictionaries.
"""
import numpy as np

C_KMS = 299792.458

# name: (line window, blue sideband, red sideband), all rest-frame Angstrom.
# Broad windows are deliberately wide. A TDE line at 10,000 km/s FWHM spans
# roughly 160 Angstrom at He II, and the Bowen complex blends N III 4640
# into He II 4686, so splitting them would only pretend to a precision the
# data don't have. One sideband is compromised and the run kept it anyway:
# 4800-4840 Angstrom sits inside the blue wing of broad H-beta, and both the
# He II and [O III] continua use it. A strong broad H-beta therefore lifts
# the fitted continuum and pushes heii_snr and oiii_snr down, sometimes
# well below zero. JOURNAL.md gives the rates in the profile-fitted set.
WINDOWS = {
    "bowen4100": ((4040, 4170), (3990, 4030), (4190, 4250)),
    "heii": ((4560, 4780), (4430, 4530), (4800, 4840)),
    "hbeta": ((4780, 4940), (4500, 4560), (5050, 5140)),
    "oiii": ((4990, 5025), (5100, 5250), (4800, 4840)),
    "fevii": ((6070, 6105), (5950, 6030), (6150, 6230)),
    "fex": ((6356, 6392), (6200, 6300), (6420, 6460)),
    "halpha": ((6450, 6680), (6200, 6350), (6800, 6950)),
    "nii": ((6570, 6600), (6200, 6350), (6800, 6950)),
}
# Narrow cores excluded from the broad windows. Calibration showed why this
# isn't optional: an ordinary star-forming galaxy puts a huge narrow H-alpha
# line inside a wide window, and the integral alone can't tell that from the
# broad wings of a disruption. The wings are the measurement.
CORES = {
    "bowen4100": [(4094, 4110)],
    "heii": [(4678, 4694), (4703, 4720), (4732, 4748)],
    "hbeta": [(4849, 4873)],
    "halpha": [(6538, 6596)],
}
CENTRES = {"bowen4100": 4100.0, "heii": 4686.0, "hbeta": 4861.0,
           "oiii": 5007.0, "fevii": 6087.0, "fex": 6374.0,
           "halpha": 6563.0, "nii": 6584.0}


def _band(w, lo, hi):
    return (w >= lo) & (w <= hi)


def _wmean(x, ivar):
    ok = np.isfinite(x) & np.isfinite(ivar) & (ivar > 0)
    if ok.sum() < 3:
        return np.nan, np.nan
    # A median, because absorption lines in a sideband would otherwise drag
    # the continuum down and invent emission in every red galaxy.
    return np.median(x[ok]), np.sum(ivar[ok]) / 2.0


def measure(wave_obs, flux, ivar, z, mask=None):
    """Return one row of rest-frame line and continuum measurements."""
    w = np.asarray(wave_obs, float) / (1.0 + z)
    f = np.asarray(flux, float).copy()
    iv = np.asarray(ivar, float).copy()
    if mask is not None:
        iv = np.where(np.asarray(mask) != 0, 0.0, iv)
    iv[~np.isfinite(f) | ~np.isfinite(iv) | (iv < 0)] = 0.0
    f[~np.isfinite(f)] = 0.0
    order = np.argsort(w)
    w, f, iv = w[order], f[order], iv[order]
    dw = np.gradient(w)
    out = {}
    for name, (win, blue, red) in WINDOWS.items():
        # Linear continuum through the weighted means of the two sidebands.
        pts = []
        for lo, hi in (blue, red):
            m = _band(w, lo, hi)
            mu, wsum = _wmean(f[m], iv[m])
            if np.isfinite(mu):
                pts.append((np.average(w[m][iv[m] > 0]), mu, wsum))
        m = _band(w, *win) & (iv > 0)
        for lo, hi in CORES.get(name, []):
            m &= ~_band(w, lo, hi)
        # FastSpecFit already owns halpha_flux and hbeta_flux, with ivar
        # columns beside them. Pixel fluxes get their own names.
        flux_key = (f"{name}_pixel_flux" if name in ("halpha", "hbeta")
                    else f"{name}_flux")
        if len(pts) < 2 or m.sum() < 10:
            out[flux_key] = np.nan
            for k in ("err", "snr", "sigma_kms", "centroid", "cont", "peak_snr"):
                out[f"{name}_{k}"] = np.nan
            continue
        (x1, y1, s1), (x2, y2, s2) = pts
        slope = (y2 - y1) / (x2 - x1)
        cont = y1 + slope * (w - x1)
        resid = f - cont
        line = np.sum(resid[m] * dw[m])
        # Pixel noise plus the continuum placement, which matters most for
        # the wide windows and is easy to forget.
        var_pix = np.sum(dw[m] ** 2 / iv[m])
        width = win[1] - win[0]
        frac = ((win[0] + win[1]) / 2 - x1) / (x2 - x1)
        var_cont = width ** 2 * ((1 - frac) ** 2 / s1 + frac ** 2 / s2)
        err = np.sqrt(var_pix + var_cont)
        pos = np.clip(resid[m], 0, None) * dw[m]
        if pos.sum() > 0:
            cen = np.sum(w[m] * pos) / pos.sum()
            var = np.sum((w[m] - cen) ** 2 * pos) / pos.sum()
            sigma = np.sqrt(max(var, 0.0)) / CENTRES[name] * C_KMS
        else:
            cen, sigma = np.nan, np.nan
        out[flux_key] = line
        out[f"{name}_err"] = err
        out[f"{name}_snr"] = line / err if err > 0 else np.nan
        out[f"{name}_sigma_kms"] = sigma
        out[f"{name}_centroid"] = cen
        out[f"{name}_cont"] = float(y1 + slope * (CENTRES[name] - x1))
        # Smoothed peak, so one hot pixel can't carry a window on its own.
        r, e = resid[m], 1.0 / np.sqrt(iv[m])
        if len(r) >= 15:
            k = np.ones(15) / 15
            sm = np.convolve(r, k, mode="valid")
            se = np.sqrt(np.convolve(e ** 2, k ** 2, mode="valid"))
            out[f"{name}_peak_snr"] = float(np.max(sm / se))
        else:
            out[f"{name}_peak_snr"] = np.nan
    # Blue continuum. A TDE adds a hot, roughly blackbody component, so the
    # short-wavelength light rises relative to the red even when the host
    # still dominates the total.
    for label, (lo, hi) in {"blue": (3950, 4350), "mid": (5100, 5600),
                            "red": (6800, 7300)}.items():
        m = _band(w, lo, hi)
        mu, _ = _wmean(f[m], iv[m])
        out[f"cont_{label}"] = mu
    out["blue_ratio"] = (out["cont_blue"] / out["cont_mid"]
                         if out.get("cont_mid", 0) and out["cont_mid"] > 0 else np.nan)
    out["score"] = score(out)
    return out


def _get(r, k, default=0.0):
    v = r.get(k, default)
    return default if v is None or not np.isfinite(v) else float(v)


def score(r):
    """One frozen ranking score, built only from the pixel measurements.

    Positive terms reward the He II/Bowen complex, Bowen 4100, and broad
    Balmer emission. The penalty is the part that does the real work against
    active nuclei: a luminous narrow [O III] line, at a level comparable to
    the broad complex, is what a long-lived narrow-line region produces and
    a fresh disruption generally hasn't had time to build.
    """
    he = min(_get(r, "heii_snr"), 15.0)
    bo = min(max(_get(r, "bowen4100_snr"), 0.0), 10.0)
    hb = min(max(_get(r, "hbeta_snr"), 0.0), 12.0)
    ha = min(max(_get(r, "halpha_snr"), 0.0), 12.0)
    fe = min(max(_get(r, "fex_snr"), 0.0) + max(_get(r, "fevii_snr"), 0.0), 8.0)
    o3 = _get(r, "oiii_flux")
    complex_flux = (max(_get(r, "heii_flux"), 0.0)
                    + max(_get(r, "halpha_pixel_flux"), 0.0) / 3)
    penalty = 0.0
    if complex_flux > 0 and o3 > 0:
        # No penalty while [O III] stays well below the broad light, then a
        # steady rise once the two become comparable.
        penalty = 8.0 * max(0.0, np.log10(o3 / complex_flux) + 0.3)
    width = _get(r, "heii_sigma_kms")
    width_bonus = 2.0 if 1200 <= width <= 9000 else 0.0
    return float(he + 0.7 * bo + 0.5 * hb + 0.5 * ha + 0.4 * fe
                 + width_bonus - penalty)
