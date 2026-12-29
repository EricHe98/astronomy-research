"""Positive broad-feature fits and independent synthetic ZTF check. No SNID.
prepare() alone needs network (+ requests, astropy). Offline routines take arrays.
"""

from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d as smooth
from scipy.optimize import nnls

DEFAULT = Path(__file__).with_name("review.npz")
STEP = 0.002
Z = np.expm1(np.arange(1 + int(np.log(1.6) / STEP)) * STEP)
REST = 3600 * np.exp(STEP * np.arange(1 - len(Z), 500))
OBS = REST[len(Z) - 1 :]
ZIA = Z[65]  # blind peak, used only for post-reveal photometry


def prepare(path, cache=None):
    """Reduce the original sequences to the independent grid and three synthetic bands."""
    import requests
    from astropy.io import fits

    cache = Path(cache or Path(path).parent)
    cache.mkdir(parents=True, exist_ok=True)

    def get(url):
        f = cache / url.rsplit("/", 1)[-1]
        if not f.exists():
            r = requests.get(url, timeout=75)
            r.raise_for_status()
            f.write_bytes(r.content)
        return f

    root = "https://sncosmo.github.io/data/"
    models, types, phases, light = [], [], [], []
    temp = np.arange(7000.0, 50001.0, 250.0)
    planck = []

    def add(name, day, wave, data):
        for t, row in zip(day, data, strict=True):
            if row.max() > 0:
                models.append(np.interp(REST, wave, row))
                types.append(name)
                phases.append(t)

    for name, v in [
        ("sn1bc", "1.1"),
        ("hyper", "1.2"),
        ("sn2p", "1.2"),
        ("sn2l", "1.2"),
        ("sn2n", "2.1"),
    ]:
        t, x, f = np.loadtxt(
            get(f"https://c3.lbl.gov/nugent/templates/{name}_flux.v{v}.dat.gz")
        ).T
        add(name, np.unique(t), np.unique(x), f.reshape(len(np.unique(t)), -1))
    sed, h = fits.getdata(get(root + "models/hsiao/Hsiao_SED_V3.fits"), header=True)

    def axis(i):
        return (
            h[f"CRVAL{i}"]
            + (np.arange(h[f"NAXIS{i}"]) + 1 - h[f"CRPIX{i}"]) * h[f"CDELT{i}"]
        )

    wave, days = axis(1), axis(2)
    add("hsiao", days, wave, sed)
    # Photon-counting AB mean f_nu up to one common constant. Hsiao grid has equal dλ.
    for band in "gRI":
        lam, throughput = np.loadtxt(
            get(root + "bandpasses/ztf/P48_" + band + ".dat")
        ).T
        tr = np.interp(wave * (1 + ZIA), lam, throughput, left=0, right=0)
        light.append(sed @ (wave * tr) / np.sum(tr / wave))
        # Observed color for a constant-temperature surface at the Ia redshift.
        B = wave[None, :] ** -5 / np.expm1(
            1.4387769e8 * (1 + ZIA) / (wave[None, :] * temp[:, None])
        )
        planck.append(B @ (wave * tr) / np.sum(tr / wave))
    models = np.array(models)
    cont = smooth(models, 0.04 / STEP, axis=1, mode="nearest")
    contrasts = (models - cont) / np.maximum(
        cont, 0.1 * cont.max(axis=1, keepdims=True)
    )
    # Per-template int16 storage. Fit amplitude is free and non-negative.
    scaled = contrasts / np.maximum(abs(contrasts).max(axis=1, keepdims=True), 1e-20)
    np.savez_compressed(
        path,
        contrast=np.rint(32000 * scaled).astype("<i2"),
        family=types,
        phase=phases,
        days=days,
        light=light,
        temp=temp,
        planck=np.array(planck) / np.array(planck)[0],
    )


def predict(lag, band, flux, se, path=DEFAULT, age=9):
    """One g+r amplitude with diagonal anchor errors. Ages are rest days from B max.
    Others incl. i use no flux fit. Return model, its 1σ normalization error,
    6–12 d sensitivity extrema. Normalization errors are fully correlated.
    """
    lag, band, flux, se = map(np.asarray, (lag, band, flux, se))
    band = np.char.lstrip(np.char.lower(band.astype(str)), "z")
    good = (
        np.isin(band, ["g", "r"])
        & (np.abs(lag) <= 1.15)
        & np.isfinite(flux + se)
        & (se > 0)
    )
    if set(band[good]) != {"g", "r"} or not np.isin(band, list("gri")).all():
        raise ValueError("provide g and r anchors, and only g,r,i bands")
    with np.load(path, allow_pickle=False) as h:
        t, lc = h["days"], h["light"]

    def fit(day):
        model = np.empty(len(lag))
        for b, seq in zip("gri", lc):
            k = band == b
            model[k] = np.interp(
                day + lag[k] / (1 + ZIA), t, seq, left=np.nan, right=np.nan
            )
        v = model[good] / se[good]
        norm = (v @ (flux[good] / se[good])) / (v @ v)
        return model * norm, model / np.linalg.norm(v)

    trial = np.array([fit(day)[0] for day in range(6, 13)])
    return (*fit(age), trial.min(axis=0), trial.max(axis=0))


def bins(x, y, w, blue=False, red=False):
    # Blue and red continuum fits have disjoint inputs.
    w = w.copy()
    for lo, hi in [
        (5573, 5584),
        (5885, 5900),
        (6294, 6309),
        (6860, 6890),
        (7590, 7670),
        (8120, 8145),
    ]:
        w[(x >= lo) & (x <= hi)] = 0
    if blue:
        w[x >= 6150] = 0
    if red:
        w[x <= 6300] = 0
    edges = np.r_[OBS * np.exp(-STEP / 2), OBS[-1] * np.exp(STEP / 2)]

    def hist(z):
        return np.histogram(x, edges, weights=z)[0]

    n = hist(w)
    f = hist(w * y) / np.maximum(n, 1e-8)

    def blur(a):
        return smooth(a, 0.04 / STEP, mode="nearest")

    c = blur(f) / np.maximum(blur((n > 0).astype(float)), 0.01)
    level = np.maximum(c, np.percentile(abs(c), 60) * 0.25)
    a = (f - c) / level
    wt = n * level**2 / (1 + 0.035**2 * n * level**2)
    lo, hi = (3800, 5950) if blue else ((6610, 7420) if red else (3800, 9250))
    wt[(OBS < lo) | (OBS > hi)] = 0
    return a, wt


def broad_emission(y, w, grid=None):
    """Flexible emission-only alternative. Neither TDE nor AGN exhaustiveness assumed."""
    best = (-1, None, None)
    grid = np.arange(0, 0.60001, 0.002) if grid is None else grid
    lines = np.array([4102, 4341, 4862, 6564, 4686, 5876, 4640, 4100])
    for fwhm in [3000, 6000, 10000, 15000, 22000, 30000]:
        wid = fwhm / 2.35482 / 299792.458
        for z in grid:
            s = np.log(OBS[:, None] / ((1 + z) * lines[None, :]))
            q = np.hypot(wid, 0.04)
            m = np.exp(-0.5 * (s / wid) ** 2) - (wid / q) * np.exp(-0.5 * (s / q) ** 2)
            m[:, (lines * (1 + z) < 3600) | (lines * (1 + z) > 9800)] = 0
            _, err = nnls(m * np.sqrt(w[:, None]), y * np.sqrt(w))
            best = max(best, (float(1 - err**2 / (w @ y**2)), float(z), fwhm))
    return best


def _clean(wavelength, flux, ivar, mask, host):
    x, y, w, m = (np.asarray(b, float) for b in (wavelength, flux, ivar, mask))
    valid = (m == 0) & (w > 0) & np.isfinite(x + y + w)
    y, w = np.where(valid, y, 0.0), np.where(valid, w, 0.0)
    if host is not None:
        for l in [
            3728.5,
            3869,
            4102,
            4342,
            4862.68,
            4960.3,
            5008.24,
            5876,
            6302,
            6549.9,
            6564.6,
            6585.3,
            6718.3,
            6732.7,
        ]:
            w[abs(x - l * (1 + host)) < 15] = 0
    return x, y, w


def classify(
    wavelength,
    flux,
    ivar,
    mask,
    path=DEFAULT,
    host=None,
    emission=True,
    min_age=0,
    z_fixed=None,
):
    """Return family -> (score, redshift, template day). host masks narrow lines only.
    'blue_to_Si' fixes phase and contrast. min_age limits Nugent explosion ages only.
    Hsiao phase is from B maximum instead. No phase cut is applied to Hsiao.
    """
    x, y, w = _clean(wavelength, flux, ivar, mask, host)
    with np.load(path, allow_pickle=False) as h:
        family, phase, T = (
            h["family"],
            h["phase"],
            h["contrast"].astype(float) / 32000.0,
        )

    def scan(t, a, wt):
        def corr(u, b):
            shifts = np.lib.stride_tricks.sliding_window_view(
                np.pad(b, len(Z) - 1), len(REST)
            )
            return u @ np.ascontiguousarray(shifts.T)

        c = np.maximum(0, corr(t, wt * a))
        n = np.maximum(corr(t * t, wt), 1e-12)
        return c * c / n / (wt @ a**2), c / n

    a, wt = bins(x, y, w)
    scores, _ = scan(T, a, wt)
    out = {}
    for name in np.unique(family):
        ix = np.flatnonzero((family == name) & ((phase >= min_age) | (name == "hsiao")))
        if not len(ix):
            continue
        i, j = np.unravel_index(scores[ix].argmax(), scores[ix].shape)
        out[str(name)] = tuple(map(float, (scores[ix[i], j], Z[j], phase[ix[i]])))
    if emission:
        out["emission"] = broad_emission(a, wt)
    ix = family == "hsiao"
    if z_fixed is not None:
        shifted = np.stack([np.interp(OBS / (1 + z_fixed), REST, t) for t in T])
        catalog = (
            np.maximum(shifted @ (wt * a), 0) ** 2
            / np.maximum((shifted**2) @ wt, 1e-12)
            / (wt @ a**2)
        )
        out["catalog_Ia"] = float(catalog[ix].max())
        out["catalog_all"] = float(catalog.max())
    sb, amp = scan(T[ix], *bins(x, y, w, blue=True))
    i, j = np.unravel_index(sb.argmax(), sb.shape)
    model = amp[i, j] * T[ix][i, len(Z) - 1 - j : len(Z) - 1 - j + len(OBS)]
    r, rw = bins(x, y, w, red=True)
    out["blue_to_Si"] = tuple(
        map(float, (1 - rw @ (r - model) ** 2 / (rw @ r**2), Z[j], phase[ix][i]))
    )
    return out


def late_checks(rank8, rank18, z8=0.0391, z18=0.0346):
    """Post-hoc comparison. Inputs are tuples of wavelength, flux, ivar, mask.
    Free kinematics for each blend. These are shape summaries, not line IDs or speeds of one shell.
    """
    from scipy.optimize import least_squares

    grid = np.arange(4000.0, 7400.0, 10.0)
    out, comp = {}, []
    for key, inputs, z, false_z in [
        ("8", rank8, z8, 0.372),
        ("18", rank18, z18, 0.366),
    ]:
        x, y, w = _clean(*inputs, z)
        a, b = bins(x, y, w)
        x0 = OBS / (1 + z)
        shape = smooth(b * a, 2) / np.maximum(smooth(b, 2), 1.0e-12)
        comp.append((np.interp(grid, x0, shape), np.interp(grid, x0, b) > 0))
        # Can the high-z emission solution survive removal of its putative H-alpha?
        k = x < 8250
        f, s = bins(x[k], y[k], w[k])
        s[OBS > 8100] = 0
        out[key] = {
            "high_z_no_Ha": broad_emission(f, s, [false_z]),
            "free_z_no_Ha": broad_emission(f, s),
        }
        # Local linear baselines and independent Gaussian multiplets. Air to vacuum.
        r = x / (1 + z)
        for lo, hi in [(6860, 6890), (7570, 7710), (8120, 8145)]:
            w[(x >= lo) & (x <= hi)] = 0
        for name, lo, hi, lines, ratio in [
            ("OI6300", 6015, 6505, [6300.3, 6363.8], [3, 1]),
            ("Ca7291", 6970, 7550, [7291.5, 7323.9], [1.5, 1]),
            ("OI7774", 7575, 8000, [7773.3], [1]),
            ("CaIR", 8310, 8950, [8498.0, 8542.1, 8662.1], [1, 1, 1]),
        ]:
            k = (r > lo) & (r < hi) & (w > 0)
            t, f, p = r[k], y[k], w[k]
            d = 299792.458 * np.log(t[:, None] / (np.array(lines) * 1.000276))

            def residual(coef):
                c, slope, amp, dv, sig = coef
                g = np.exp(-0.5 * ((d - dv) / sig) ** 2) @ ratio / sum(ratio)
                return np.sqrt(p) * (
                    c + slope * (t - (lo + hi) / 2) * 0.01 + amp * g - f
                )

            fit = least_squares(
                residual,
                [np.median(f), 0, np.median(f) * 0.3, -500.0, 2500.0],
                bounds=(
                    [-np.inf, -np.inf, 0, -5000.0, 700],
                    [np.inf, np.inf, np.inf, 5000.0, 6500.0],
                ),
            )
            if not fit.success:
                raise RuntimeError(fit.message)
            out[key][name] = [round(fit.x[3]), round(fit.x[4] * 2.35482)]
    (a, i), (b, j) = comp
    for hi in (7400, 7100, 6200):
        use = i & j & (grid < hi)
        out[f"r{hi}"] = float(np.corrcoef(a[use], b[use])[0, 1])
    return out


def foreground(inputs, host=0.0391):
    """Give the foreground hypothesis independent Balmer, He, O, Ca and Paschen peaks."""
    x, y, w = _clean(*inputs, host)
    a, b = bins(x, y, w)
    labs = np.array(
        [
            3971,
            4102,
            4342,
            4863,
            6565,
            3889,
            4027,
            4389,
            4473,
            4687,
            4923,
            5017,
            5413,
            5877,
            6680,
            7067,
            7283,
            4641,
            4960,
            5008,
            6302,
            6366,
            7776,
            8449,
            8500,
            8544,
            8665,
            8753,
            8865,
            9017,
            9232,
        ]
    )
    out = {}
    for mode in ("free", "ordered"):
        best = (-1.0,)
        for v in range(-1200, 1201, 300):
            for fwhm in (
                600,
                1000,
                1500,
                2000,
                3000,
                4000,
                5000,
                6000,
                8000,
                10000,
                12000,
                15000,
                20000,
            ):
                width = fwhm / 2.35482 / 299792.458
                s = np.log(OBS[:, None] / labs[None, :]) - v / 299792.458
                q = np.hypot(width, 0.04)
                A = np.exp(-0.5 * (s / width) ** 2) - width / q * np.exp(
                    -0.5 * (s / q) ** 2
                )
                if mode == "ordered":
                    A[:, -4:] = A[:, -4:] @ np.tri(
                        4
                    )  # P9 >= P10 >= P11 >= P12. Sensitivity only.
                coef, err = nnls(A * np.sqrt(b[:, None]), a * np.sqrt(b))
                score = 1 - err**2 / (b @ a**2)
                if score > best[0]:
                    p = coef[-4:]
                    best = (
                        float(score),
                        v,
                        fwhm,
                        (p if mode == "free" else np.cumsum(p)).tolist(),
                    )
        out[mode] = best
    return out


def paschen(inputs):
    """Can the ~9000 A peak stand for a foreground Paschen line?
    Let peaks be arbitrary. Compare neighboring Paschen 9 and 8 to Paschen 10.
    """
    x, y, w = _clean(*inputs, None)
    peaks = np.array([8752.9, 8865.2, 9017.4, 9229.0 * 1.000275, 9546.0 * 1.000275])
    results = []
    for a, b in [(0, 0), (9300, 9500), (9290, 9550)]:
        use = (x > 8690) & (x < 9800) & (w > 0) & ~((x > a) & (x < b))
        # Equally weighted 20-A means and a non-negative Bernstein continuum.
        edges = np.arange(8690, 9801, 20)

        def hist(v):
            return np.histogram(x[use], edges, weights=v[use])[0]

        n = hist(w)
        r, f = (hist(v * w)[n > 0] / n[n > 0] for v in (x, y))
        for degree in (1, 2):
            t = (r - 8690) / 1110
            poly = np.array(
                [1 - t, t] if degree == 1 else [(1 - t) ** 2, 2 * t * (1 - t), t * t]
            ).T
            keep = (np.inf,)
            for v in range(-1800, 1801, 300):
                for fwhm in range(3500, 14501, 500):
                    u = (299792.458 * np.log(r[:, None] / peaks) - v) / (fwhm / 2.35482)
                    A = np.column_stack([poly, np.exp(-0.5 * u * u)])
                    coef, err = nnls(A, f)
                    if err < keep[0]:
                        keep = (err, v, fwhm, coef[-5:])
            results.append(keep)
    return np.array([[v, fwhm, *coef] for _, v, fwhm, coef in results])


def reduce_spec(raw):
    """Coadd native DESI bins within 0.0005 ln(wavelength), retaining errors."""
    x, y, w, m = raw
    q = (m == 0) & (w > 0) & np.isfinite(x + y + w)
    # Exactly four new bins per 0.002 template comparison bin.
    h = np.floor(np.log(x[q] / 3600) / 0.0005 + 2).astype(int)
    a, ii = np.unique(h, return_inverse=True)
    t = w[q]
    iv = np.bincount(ii, weights=t)
    return np.stack(
        [np.bincount(ii, weights=z[q] * t) / iv for z in (x, y)] + [iv]
    ).astype("f4")


def unpack(a):
    x, y, w = a.astype(float)
    return (x, y, w, np.zeros_like(w))


def line_centers(inputs, z):
    """Independent line-by-line test at a specified narrow-line redshift."""
    from scipy.optimize import least_squares

    x, y, w = _clean(*inputs, None)
    results = []
    for rest in (3728.5, 4862.68, 4960.3, 5008.24, 6564.6):
        mid = rest * (1 + z)
        k = (abs(x - mid) < 13) & (w > 0)
        if k.sum() < 6:
            continue
        t = x[k] - mid
        f = y[k]
        wt = np.sqrt(w[k])

        # Instrumentally unresolved emission or unresolved [O II] blend.
        def delta(p):
            c, g, amp, off, width = p
            return (c + g * t + amp * np.exp(-0.5 * ((t - off) / width) ** 2) - f) * wt

        cf = least_squares(
            delta,
            [np.median(f), 0, np.ptp(f), 0, 2],
            bounds=([-np.inf, -np.inf, 0, -4, 1], [np.inf, np.inf, np.inf, 4, 4]),
        )
        assert cf.success
        A = np.c_[wt, t * wt]
        miss = (
            np.linalg.norm(A @ np.linalg.lstsq(A, wt * f, rcond=None)[0] - wt * f) ** 2
        )
        results.append([rest, (mid + cf.x[3]) / rest - 1, miss - 2 * cf.cost, cf.x[4]])
    return np.array(results)


def pulse_rivals(g, path):
    """Sensitivity to shape, color and shared per-filter reference offsets.

    Fit one common amplitude on all dates for a fair comparison. The Hsiao
    prediction normalized only near DESI is evaluated separately.
    """
    from scipy.linalg import solve_triangular
    from scipy.optimize import least_squares

    lag, obs, err = (g[t].to_numpy(float) for t in ("lag", "flux", "se"))
    sel = np.array([list("gri").index(v[-1]) for v in g.band])
    with np.load(path, allow_pickle=False) as p:
        temps, color = p["temp"], p["planck"]
    tmpl = predict(lag, g.band, obs, err, path)[0]
    weights = np.eye(3)[sel]

    def model(params, mode):
        peak, rise, decay, temp = params
        elapsed = lag - peak
        scale = np.exp(np.minimum(0.0, elapsed) / rise)
        t = np.maximum(elapsed, 0.0) / decay
        scale *= np.power(1 + t, -5 / 3) if mode == "power" else np.exp(-t)
        return scale * np.array([np.interp(temp, temps, c) for c in color])[sel]

    def compare(shared):
        L = np.linalg.cholesky(np.diag(err**2) + shared**2 * (weights @ weights.T))
        wt = solve_triangular(L, np.eye(len(err)), lower=True)
        y = wt @ obs

        def rms(m, detail=False):
            v = wt @ m
            scale = max(0.0, v @ y / (v @ v))
            return (
                (np.sum((y - scale * v) ** 2), scale * m) if detail else y - scale * v
            )

        result = {"Ia": rms(tmpl, True)}
        for mode in ("power", "exponential"):
            best = np.inf
            for peak in [-22.0, -11.0, -4.0, -1.0]:
                for temp in (9000, 28000):
                    fit = least_squares(
                        lambda p: rms(model(p, mode)),
                        [peak, 8.0, 18.0, temp],
                        bounds=(
                            [-24.0, 1.0, 1.0, temps.min()],
                            [0.0, 40.0, 180.0, temps.max()],
                        ),
                        x_scale="jac",
                    )
                    if fit.success and 2 * fit.cost < best:
                        best = 2 * fit.cost
                        result[mode] = (*rms(model(fit.x, mode), True), fit.x)
            assert np.isfinite(best)
        return result

    return {k: compare(k) for k in (0.0, 3.0, 6.0)}
