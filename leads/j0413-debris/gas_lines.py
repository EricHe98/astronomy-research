"""Score anonymized spectra for the same broad Ca II feature at three wavelengths."""

import numpy as np
from scipy.ndimage import gaussian_filter1d

CA = np.array([8500.36, 8544.44, 8664.52])  # SDSS vacuum line list, Angstrom
C = 299792.458
# Shift, horn distance and Gaussian width in km/s. Includes single broad humps.
BANK = np.asarray(
    [
        (v, k, s)
        for v in [-140.0, 0.0, 140.0]
        for k, s in [
            (0.0, 210.0),
            (0.0, 380.0),
            (190.0, 100.0),
            (320.0, 120.0),
            (450.0, 155.0),
            (570.0, 145.0),
        ]
    ]
)
OFFSETS = [-565.0, -325.0, 0.0, 330.0, 575.0]


def scatter(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def continuum(w, y, iv, centers):
    # Infer the continuum from sidebands. Exclude the triplet, adjacent H lines
    # and deep atmospheric bands. Do not sigma-clip the emission windows.
    dist = np.min(abs(w[:, None] - centers), axis=1)
    safe = (dist > 23.0) & (w > centers[0] - 170.0) & (w < centers[-1] + 175.0)
    for l in [8130, 8205, 8469, 8502, 8546, 8601, 8667, 8753, 8865, 9017, 9231]:
        safe &= abs(w - l) > 11
    for lo, hi in [(7590, 7700), (8100, 8350), (8920, 9130), (9270, 9630)]:
        safe &= ~((w >= lo) & (w < hi))
    if safe.sum() < 42:
        return None
    a = (w - np.mean(centers)) / 200
    X = np.column_stack([np.ones(len(w)), a, a * a])
    weight = np.minimum(iv, np.quantile(iv[safe], 0.90))
    ok = safe.copy()
    for step in range(4):
        if sum(ok) < 34:
            return None
        A = X[ok]
        H = A.T * weight[ok]
        if np.linalg.cond(H @ A) > 2.0e3:
            return None
        cov = np.linalg.inv(H @ A)
        line = X @ (cov @ (H @ y[ok]))
        norm = (y - line) * np.sqrt(weight)
        level = max(1.0, scatter(norm[ok]))
        if step < 3:
            ok = safe & (abs(norm) < 3.5 * level)
    if np.any(line[dist < 24] <= 0):
        return None
    # Empirical resampling covariance floor: normalized fluctuations of 3, 6 and
    # 10-pixel contiguous sums in the sidebands. Include their correlations.
    residual = np.where(ok, norm, 0.0)
    factor = level
    for n in (3, 6, 10):
        bins = np.ones(n)
        sel = (np.convolve(ok, bins, "valid") == n) & (w[n - 1 :] - w[: 1 - n] < 2.6 * n)
        if sel.sum() >= 20:
            sums = np.convolve(residual, bins, "valid")[sel] / np.sqrt(n)
            factor = max(factor, scatter(sums))
    return X, cov, weight, line, norm, factor


def test(w, y, iv, shift=0.0, detail=False):
    centers = CA + shift
    valid = np.isfinite(w + y + iv) & (iv > 0) & (w > centers[0] - 175) & (w < centers[-1] + 180)
    w, y, iv = w[valid], y[valid], iv[valid]
    miss = dict(eligible=False, flag=False)
    if len(w) < 80:
        return miss
    assert (np.diff(w) > 0).all()
    fit = continuum(w, y, iv, centers)
    if fit is None:
        return miss
    X, cov, wt, line, norm, scale = fit
    vel = C * (w[None, :] / centers[:, None] - 1)
    section = abs(vel) < 730.0
    # Reject poor support in any one line, even for an overwhelming single peak.
    if (section.sum(axis=1) < 12).any():
        return miss
    around = section.any(axis=0)
    snr = float(np.median(line[around] * np.sqrt(wt[around])))
    if snr < 3.0:
        return dict(**miss, snr=snr)
    # Fit the flux scale of each template on top of a common quadratic continuum.
    # Its prediction uncertainty contributes correlated noise to all three lines.
    origin, peak, width = BANK.T[:, :, None, None]
    v = vel[None, :, :] - origin
    phi = (
        np.exp(-0.5 * ((v - peak) / width) ** 2) + np.exp(-0.5 * ((v + peak) / width) ** 2)
    ) * section
    p = phi * wt

    def measure(lin, compressed):
        # lin times y returns the weighted excess in each matched filter.
        signal = lin @ (y - line)
        aux = lin @ X
        var = (compressed**2).sum(axis=-1) + np.sum((aux @ cov) * aux, axis=-1)
        return signal / np.sqrt(np.maximum(1.0e-30, var)) / scale

    individual = measure(p, phi * np.sqrt(wt))
    together = measure(p.sum(axis=1), phi.sum(axis=1) * np.sqrt(wt))
    wings = np.where(abs(v) > 165.0, phi, 0.0).sum(axis=1)
    wingz = measure(wings * wt, wings * np.sqrt(wt))
    j = int(np.argmax(together))
    one = individual[j]
    top = together[j]
    flag = top >= 6 and np.min(one) > 0 and np.median(one) >= 2 and wingz[j] >= 4
    # Direct signed line strengths with equal-velocity windows. Positive is emission.
    dl = w * np.log(10) * 0.0001
    ew = section @ ((y - line) / line * dl)
    out = dict(
        eligible=True,
        flag=bool(flag),
        snr=snr,
        inflation=scale,
        score=top,
        wing=wingz[j],
        blue=one[0],
        middle=one[1],
        red=one[2],
        center=BANK[j, 0],
        peak=BANK[j, 1],
        width=BANK[j, 2],
        sum_ew=ew.sum(),
        ew1=ew[0],
        ew2=ew[1],
        ew3=ew[2],
    )
    if detail:
        out.update(w=w, y=y, iv=iv, line=line, section=section, velocity=vel)
    return out


def emission(w, rng, ew):
    # Independent injection: photons from an optically thick Keplerian annulus,
    # emissivity proportional to r^-q per unit area, with azimuthal asymmetry.
    mass = rng.uniform(0.48, 0.85)
    inc = np.arccos(rng.uniform(0, 1))
    r0 = rng.uniform(0.14, 0.45)
    r1 = rng.uniform(max(0.55, r0 * 1.4), 1.2)
    q = rng.uniform(1.0, 2.9)
    radius = np.geomspace(r0, r1, 72)[:, None]
    angle = np.linspace(0.0, 2 * np.pi, 240, endpoint=False)[None, :]
    speed = np.sqrt(mass * 1.3271244e11 / (radius * 695700.0)) * np.sin(inc)
    v = speed * np.cos(angle) + rng.normal(-25.0, 40.0)
    weights = radius ** (2.0 - q) * (
        1 + rng.uniform(0, 0.8) * np.cos(angle + rng.uniform(0, 2 * np.pi))
    )
    weights = weights / weights.sum()
    ratio = rng.uniform(0.7, 1.3, 3)
    ratio /= ratio.sum()
    # Oversample in velocity before averaging over actual log-grid detector pixels.
    edges = np.arange(-1805.0, 1810.0, 10.0)
    b = np.histogram(v, weights=weights, bins=edges)[0]
    lsf = rng.uniform(55.0, 92.0)
    cdf = np.r_[0.0, np.cumsum(gaussian_filter1d(b, lsf / 10.0, mode="constant"))]
    out = np.zeros_like(w, dtype=float)
    for frac, lam in zip(ratio, CA):
        low = C * (w * 10 ** (-0.00005) / lam - 1)
        high = C * (w * 10 ** (0.00005) / lam - 1)
        out += (
            frac
            * ew
            * (np.interp(high, edges, cdf) - np.interp(low, edges, cdf))
            / (w * np.log(10) * 0.0001)
        )
    return out, float(np.max(speed)), float(np.degrees(inc))
