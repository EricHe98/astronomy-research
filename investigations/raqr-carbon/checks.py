"""Retrospective pointing, flux and shape tests. Do not use an unobserved epoch as a limit."""

import numpy as np
from scipy.ndimage import gaussian_filter

from legacy import CIV, C
from spectra import PAIRS, metrics, weights


def line_context(d):
    """Retrospective. C and O share G160M. Individual ions may have different centering."""
    from legacy import WINDOWS

    total, ew = [], []
    for yr in ("24", "25"):
        sums, widths = [], []
        for key in ("C", "O", "N", "Si"):
            spec = d[yr + key]
            flux = metrics(spec, key)[0][:2].sum()
            sums.append(flux)
            # Quote flux / local fitted background at the doublet midpoint.
            wave = spec[0]
            base = np.interp(PAIRS[key][0].mean(), wave, weights(spec, key)[1])
            widths.append(flux / base)
        w, y = d[yr + "He"]
        x = w - 1640.42
        m = (abs(x) > 2.5) & (abs(x) < 4.5)
        coef = np.polyfit(x[m], y[m], 1)
        samples = (y - np.polyval(coef, x)) * np.gradient(w)
        he = [samples[abs(x) < h].sum() for h in (1, 1.5, 2)]
        print("He II region", yr, "flux at three widths", np.round(he, 3))
        total.append([*sums, he[1]])
        ew.append([*widths, he[1] / coef[1]])

    def grid(k, year):
        return np.array(
            [
                metrics(d[year + k], k, shift=s, window=w, continuum=c)[0][:2].sum()
                for w in WINDOWS
                for c in ("linear", "outer", "flat")
                for s in range(-60, 61, 10)
            ]
        )

    ca, cb, oa, ob = [grid(k, y) for k in "CO" for y in ("24", "25")]
    common = ob / oa / (cb / ca)
    adverse = ob.min() / oa.max() / (cb.max() / ca.min())
    return np.array(total), np.array(ew), [common.min(), adverse]


def near_context(d):
    """Emission widths and a C III] doublet overlap diagnostic, not a density fit."""
    widths, contrasts = [], []
    for k in [1, 2]:
        for year in ("24", "26"):
            rows, tests = [], []
            for fp in ("", "1", "4"):
                cut = d[year + "n" + str(k) + fp]
                for edge in (0, -0.5, 0.5, 1):
                    for constant in (False, True):
                        a, profile = nuv(cut, k, edge, constant)
                        rows.append(a[0] / a[2])
                if k == 1:
                    # Same width and 2.051 Å doublet separation around the strongest 0.6 Å.
                    a, profile = nuv(cut, k)
                    wave = cut[0]
                    flux = profile * np.gradient(wave)
                    for half in (0.3, 0.2, 0.4, 0.5, 0.6):
                        blue, red = [
                            flux[abs(wave - a[4] + delta) < half].sum()
                            for delta in (2.051, 0)
                        ]
                        tests.append(blue / red)
            widths.append([rows[0], min(rows), max(rows)])
            if k == 1:
                contrasts.append([tests[0], min(tests), max(tests)])
    return np.array(widths), np.array(contrasts)


def nuv(spec, k, edge=0, constant=False, counts=False):
    # C III] doublet and C II]-dominated blend, including their neighboring lines.
    w, y, e, q, wt, g = spec
    mid, half = (1908, 3) if k == 1 else (2326, 4)
    if counts:
        y = g / np.gradient(w)
        e = np.full_like(e, np.nan)
    x = w - mid
    sel = abs(x) < half + edge
    ok = (wt > 0) & ((q.astype(int) & 152) == 0)
    assert ok[sel].all()
    bg = (abs(x) < half + edge + 3) & ~sel & ok
    D = np.column_stack([np.ones(len(x)), x])[:, : 1 if constant else 2]
    P = np.linalg.pinv(D[bg])
    base = D @ P @ y[bg]
    L = np.gradient(w) * sel
    L[bg] -= L @ D @ P
    F = L @ y
    # Most concentrated 0.60 A anywhere, integrating fractional edge pixels.
    # A wavelength shift alone cannot produce a higher maximum at fixed total flux.
    grid = np.arange(mid - half, mid + half, 0.005)
    dx = np.gradient(w)
    left = w - dx / 2
    cum = np.r_[0, np.cumsum(sel * (y - base) * dx)]
    edgegrid = np.r_[left, w[-1] + dx[-1] / 2]
    a = np.interp(grid + 0.3, edgegrid, cum) - np.interp(grid - 0.3, edgegrid, cum)
    return np.array(
        [F, np.linalg.norm(L * e), base[sel].mean(), a.max() / F, grid[a.argmax()]]
    ), y - base


def acq(a):
    # Center on the strongest smoothed knot. Detector counts without an aperture correction.
    cy, cx = np.unravel_index(np.argmax(gaussian_filter(a.astype(float), 1.5)), a.shape)
    y, x = np.indices(a.shape)
    r = np.hypot(y - cy, x - cx)
    rates = []
    for lo, hi in [(75, 100), (60, 75), (85, 100)]:
        sky = (r >= lo) & (r < hi)
        rates.append(
            [(a[r < rad] - a[sky].mean()).sum() / 52 for rad in (5, 10, 20, 35, 50)]
        )
    return np.array(rates), (cy, cx)


def slitless(d, yr):
    # Median count position for source plus background. Includes trace effects.
    out = []
    y = np.arange(452.5, 500)
    w = 1542.025 + 0.05 * np.arange(300)
    for i in range(1, 5):
        counts = d[yr + "map" + str(i)]

        def med(m, counts=counts):
            n = counts[:, m].sum(axis=1) * (abs(y - 476) < 14)
            return np.interp(n.sum() / 2, np.r_[0, n.cumsum()], np.arange(452.0, 501.0))

        medians = [med(abs(w - l) < 0.98) for l in [*CIV, 1544, 1555]]
        out.append(medians)
    return np.array(out)


def recenter(spec):
    # Profile-based rather than an assumed systemic velocity. Test what a common
    # zero-point displacement does to the integrated ratio.
    from scipy.ndimage import gaussian_filter1d

    w, y = spec[:2]
    a = gaussian_filter1d(y, 3)
    v = C * (w / 1666.150 - 1)
    j = np.argmax(np.where(abs(v) < 160, a, -np.inf))
    return v[j]


def aperture(d, year):
    # Coarse count test. Grid-wire holes can bias one exposure so show the full range.
    w = 1542.025 + 0.05 * np.arange(300)
    y = np.arange(452.5, 500)
    o = []
    for i in range(1, 5):
        x = d[year + "map" + str(i)]
        r = []
        for radius in (5, 10, 18, 24):
            n = x[abs(y - 476.5) < radius].sum(axis=0)
            s = np.array([w, n, n**0.5, np.zeros(len(w)), np.ones(len(w))])
            a = weights(s)[0] @ n
            r.append(a[0] / a[1])
        o.append(r)
    return np.array(o)


def broaden(s, k, extra):
    # Give the rival the full added FWHM, ignoring the native blur in the 2026 profile.
    from scipy.ndimage import gaussian_filter1d

    t = s.copy()
    t[1] = gaussian_filter1d(t[1], (extra / 2.35482) / np.median(np.diff(t[0])))
    return nuv(t, k)[0][3]


def nulls(d, k):
    from scipy.optimize import brentq

    a, b = [d[f"{yr}n{k}"] for yr in ["24", "26"]]
    fa, fb = (nuv(s, k)[0][3] for s in [a, b])
    odds = fb * (1 - fa) / (fa * (1 - fb))
    return (
        odds,
        broaden(b, k, 0.25),
        brentq(lambda extra: broaden(b, k, extra) - fa, 0.05, 2.0),
    )


def grouped(d, k):
    # A bounding envelope, not independent experiments.
    z = []
    for yr in ["24", "26"]:
        a = []
        for fp in ("", "1", "4"):
            for edge in [-0.5, 0, 0.5, 1.0]:
                for v in [False, True]:
                    a.append(nuv(d[f"{yr}n{k}{fp}"], k, edge, v)[0])
        z.append(np.array(a))
    a, b = z
    ratio = np.array([b[:, 0].min() / a[:, 0].max(), b[:, 0].max() / a[:, 0].min()])
    return (
        np.array([[v[:, 3].min(), v[:, 3].max()] for v in z]),
        ratio,
        ratio * np.array([0.95 / 1.05, 1.05 / 0.95]),
    )


def carbon_control(d, yr):
    s = d[yr + "C"]
    o = metrics(d[yr + "O"], "O")[0]
    deficit = abs(0.4 * o[1] - o[0])
    a = metrics(s)[0]
    big = np.array(
        [
            metrics(s, shift=j, window=w, continuum=co)[1][0]
            for j in range(-60, 61, 10)
            for w in [(-210, 150), (-160, 100), (-250, 200)]
            for co in ["linear", "flat", "outer"]
        ]
    )
    z = metrics(s, shift=recenter(d[yr + "O"]) + 30)[1][0]
    return np.array(
        [
            deficit,
            (a[0] - deficit) / (a[1] + deficit),
            (a[0] + deficit) / (a[1] - deficit),
            big.min(),
            big.max(),
            z,
        ]
    )


def transverse(arr, k, side=28, core=17):
    # Each bin is 0.05 A. The signal bands span 6 and 8 A. Each background is 3 A.
    r = arr[45 - side : 46 + side]
    scale = (6 if k == 1 else 8) / 6
    sky = scale * (r[:, :60].sum(axis=1) + r[:, -60:].sum(axis=1))
    u = r[:, 60:-60].sum(axis=1) - sky

    def frac(x):
        a = np.convolve(x, np.ones(core), "valid")
        return a.max() / x.sum()

    return np.array([u.sum(), frac(u), frac(sky)]), u, sky


def extra_light(d, k, high_ratio):
    """Minimum core fraction of an added source if the 2024 scene is unchanged.

    In any late core the old scene contributes at most its own best core.
    No registration is assumed. Use matched 57-row boxes and calibrated ratios,
    not raw ratios, because the redder detector response changed between visits.
    """
    g = d["monitor"]
    psf = g[g[:, 1] == (1921 if k == 1 else 2410), 4:]
    rows = []
    for width in (13, 17, 21):
        best = max(np.convolve(r, np.ones(width), "valid").max() / r.sum() for r in psf)
        for fp in (1, 4):
            keys = [f"{yr}n{k}{fp}" for yr in (24, 26)]
            a, b = [nuv(d[key], k)[0][0] for key in keys]
            old, new = [transverse(d[key + "sky"], k, core=width)[0][1] for key in keys]
            ratios = np.array([b / a, high_ratio])
            needed = (ratios * new - old) / (ratios - 1)
            rows.append([width, fp, best, *needed])
    return np.array(rows)


def projection(img, meta, angle=94.86, radius=1.25, positive=True):
    from scipy.signal import find_peaks

    a, wt = img
    cd = np.array(meta["cd"])
    y, x = np.indices(a.shape)
    use = np.isfinite(a) & (wt > 0)
    peak = np.argmax(np.where(use & (np.hypot(x - 100, y - 100) < 25), a, -np.inf))
    cy, cx = np.unravel_index(peak, a.shape)
    dx = x - cx
    dy = y - cy
    E = cd[0, 0] * dx + cd[0, 1] * dy
    N = cd[1, 0] * dx + cd[1, 1] * dy
    r = np.hypot(E, N)
    sky = np.median(a[(r > 2) & (r < 3) & use])
    v = np.where(use, a - sky, 0)
    if positive:
        v = v.clip(min=0)
    inside = r < radius
    assert wt[cy, cx] > 0
    # Split each pixel 5 x 5 to avoid spikes at the camera sampling frequency.
    ang = np.deg2rad(angle)
    xt = np.sin(ang) * E + np.cos(ang) * N
    grid = np.linspace(-1.5, 1.5, 301)
    offset = (np.arange(5) - 2) / 5.0
    du, dv = np.array([np.sin(ang), np.cos(ang)]) @ cd
    sub = (du * offset[:, None] + dv * offset).ravel()
    prof = np.histogram(
        (xt[inside, None] + sub).ravel(), grid, weights=np.repeat(v[inside], 25) / 25
    )[0]
    frac = np.max(np.convolve(prof, np.ones(40), "valid")) / prof.sum()
    smooth = gaussian_filter(prof, 0.1 / 0.0235482)
    peaks = find_peaks(smooth)[0]
    j = np.argmax(smooth)
    delta = abs(peaks - j)
    rivals = peaks[(delta >= 20) & (delta <= 45)]
    ratio = max(smooth[rivals], default=0) / smooth[j]
    return np.array(
        [frac, ratio, a[cy, cx] * max(meta["seconds"]), np.mean(~use[inside])]
    ), (grid[:-1] + 0.005, smooth, E, N, v)
