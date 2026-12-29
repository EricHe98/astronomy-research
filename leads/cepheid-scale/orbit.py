"""Sky and clock projections. Time is JD - 2400000. Lengths are AU or mas."""

import numpy as np

EPOCH = 57936.875
RAD = np.pi / 180.0
TAU = np.pi * 2
AU = 1731.45684


def elements(p, e, w, tp):
    return np.array([p, e, RAD * w, TAU * (EPOCH - tp) / p])


def orbit(t, z):
    p, e, w, m = np.moveaxis(np.asarray(z)[..., :4], -1, 0)[..., None]
    M = m + TAU * (t - EPOCH) / p
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(10):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x = np.cos(E) - e
    y = np.sqrt(1 - e**2) * np.sin(E)
    return x * np.cos(w) - y * np.sin(w), x * np.sin(w) + y * np.cos(w)


def select(a, bright=False, allccd=False):
    x = np.array(a).copy()
    if allccd:
        x[:, 3:5] = x[:, 6:8]
    else:
        x = x[x[:, 5] >= 3]
    x[:, 4] = np.hypot(x[:, 4], 0.25 if bright else 0.045)
    return x


def plate(x):
    t, th, par = x[:, :3].T
    n, e = np.cos(th * RAD), np.sin(th * RAD)
    yr = (t - EPOCH) / 365.25
    return np.c_[n, e, yr * n, yr * e, par]


def fit(x, extra):
    A = np.column_stack((plate(x), extra))
    B = A / x[:, 4, None]
    y = x[:, 3] / x[:, 4]
    v = np.linalg.lstsq(B, y, rcond=None)[0]
    r = y - B @ v
    return r @ r, v, r


def scan(x):
    A = plate(x) / x[:, 4, None]
    q = np.linalg.qr(A)[0]
    y = x[:, 3] / x[:, 4]
    r = y - q @ (q.T @ y)
    f = np.linspace(1 / 2500, 1 / 100, 3601)
    ph = TAU * f[:, None] * (x[:, 0] - EPOCH)
    H = np.stack([np.sin(ph), np.cos(ph)], axis=-1) / x[:, 4, None]
    B = np.concatenate([H * A[None, :, j, None] * x[None, :, 4, None] for j in [0, 1]], axis=-1)
    B -= q @ (q.T @ B)
    L = B.swapaxes(1, 2)
    h = L @ r
    gain = np.sum(h * np.linalg.solve(L @ B, h[..., None])[..., 0], axis=1)
    j = np.argmax(gain)
    return 1 / f[j], gain[j], r @ r


def ti(x, z):
    U, V = orbit(x[:, 0], z)
    n, e = plate(x)[:, :2].T
    return np.stack([U * n, U * e, V * n, V * e], axis=-1)


def orient(x, z):
    chisq, b, r = fit(x, ti(x, z))
    M = b[5:].reshape(2, 2)
    a = np.linalg.svd(M, compute_uv=False)[0]
    inc = np.arccos(np.clip(np.linalg.det(M) / a**2, -1.0, 1.0)) / RAD
    return np.array([chisq, b[4], a, inc])


# Period in days, eccentricity, spectroscopic omega in degrees, JD-2400000
SPEC = {
    "V1334": (1932.8, 0.233, 229.8, 53316.75),
    "SU": (549.077, 0.339, 223.16, 43765.94),
    "V350": (1466.15, 0.351, 285.02, 50556.17),
    "FN": (1.2917 * 365.25, 0.218, 42.07, 56407.87),
}
TILTS = {"V1334": 124.94, "SU": 81.28, "V350": 48.34}


def read(a, k, allccd=False, floor=None):
    x = select(a, k in ("SU", "V1334"), allccd)
    if floor is not None:
        x[:, 4] = np.hypot(x[:, 4], floor)
    return x


def phase(x, k):
    return ti(x, elements(*SPEC[k]))


def linear(x, W, nuis=None):
    X = plate(x)
    if nuis is not None:
        X = np.column_stack([X, nuis])
    A = X / x[:, 4, None]
    b = np.linalg.pinv(A)
    r = np.c_[x[:, 3], W] / x[:, 4, None]
    rp = r - A @ (b @ r)
    return rp[:, 0], rp[:, 1:], b @ r


def fit_orbit(x, W, nuis=None):
    # At fixed node the first coefficient is the semimajor axis, the
    # second is a cos(i). Search both poles, including the face-on edges.
    from scipy.optimize import minimize_scalar

    r, B, pars = linear(x, W, nuis)
    C = B.T @ B
    D = B.T @ r

    def opt(angs):
        u = np.cos(angs)
        v = np.sin(angs)
        z = np.zeros_like(u)
        A = np.stack([np.stack([u, v, z, z], axis=-1), np.stack([z, z, -v, u], axis=-1)], axis=-2)
        L = A @ C @ A.swapaxes(-1, -2)
        d = A @ D
        t = np.linalg.solve(L, d[..., None])[..., 0]
        valid = abs(t[..., 1]) <= abs(t[..., 0])
        gain = (d * t).sum(axis=-1)
        for s in [-1, 1]:
            g = np.array([1, s])
            scale = (d @ g) / (g @ L @ g)
            alt = scale * (d @ g)
            use = ~valid | (alt > gain)
            gain = np.where(use, alt, gain)
            t = np.where(use[..., None], scale[..., None] * g, t)
            valid = np.ones_like(valid)
        return gain, t, A

    grid = np.linspace(0, np.pi, 91)[:-1]
    n = grid[np.argmax(opt(grid)[0])]
    res = minimize_scalar(
        lambda a: -opt(a)[0],
        bounds=(n - 0.04, n + 0.04),
        method="bounded",
        options={"xatol": 1e-10},
    )
    assert res.success
    n = res.x
    gain, (a, c), A = opt(n)
    b = np.array([a, c]) @ A
    p = pars[:, 0] - pars[:, 1:] @ b
    e = r - B @ b
    chi = e @ e
    inc = np.arccos(np.clip(c / a, -1, 1)) / RAD
    return np.array([chi, p[4], abs(a), inc, (n / RAD + 180 * (a < 0)) % 360, gain]), e


def waves(t, p, h=4):
    phi = TAU * (t - EPOCH)[:, None] / p * np.arange(1, h + 1)
    return np.column_stack((np.cos(phi), np.sin(phi)))


def rvterms(t):
    z = elements(*SPEC["FN"])
    u, v = orbit(t, z)
    den = 1 - z[1] * (u * np.cos(z[2]) + v * np.sin(z[2]) + z[1])
    return np.c_[u / den + z[1] * np.cos(z[2]), v / den + z[1] * np.sin(z[2])]


def vfit(rv, p=5.32417, h=4, floor=1.0):
    t, y, err = rv.T
    s = np.hypot(err, floor)
    A = np.column_stack((np.ones(len(t)), waves(t, p, h), rvterms(t)))

    def solve(m, z):
        x = m / s[:, None]
        b = np.linalg.lstsq(x, z / s, rcond=None)[0]
        r = (z - m @ b) / s
        return b, r @ r

    b, chi = solve(A, y)
    _, rest = solve(A[:, :-2], y)
    _, fixed = solve(A[:, :-2], y - 21.908 * A[:, -2])
    return np.r_[b[-2:], chi, rest, fixed], y - A[:, :-2] @ b[:-2]


def groups(t, width=182.625):
    return np.floor((t - 56840.0) / width).astype(int)


def jack(x, func, idx=None):
    if idx is None:
        idx = groups(x[:, 0])
    res = np.asarray([func(x[idx != k]) for k in np.unique(idx)])
    return np.std(res, axis=0) * np.sqrt(len(res) - 1), res


G_PERIOD = 1 / 0.18782299463911215
FM = 0.47773
A1 = 0.9273


def masses(i, m2=4.09, func=FM):
    return (m2 * np.sin(i * RAD)) ** 1.5 / np.sqrt(func) - m2


def shape(w, z):
    a, inc, node = z[2:5]
    n = node * RAD
    c = np.cos(inc * RAD)
    return a * w @ np.array([np.cos(n), np.sin(n), -c * np.sin(n), c * np.cos(n)])


def fit_case(x, light=0, z=None, nuis=None, m2=4.09):
    # F_G is total flux. B=M2/(M1+M2). Relative to mean
    # photocentre axis, scale by (B-beta(t))/(B-beta).
    if z is None:
        z = elements(*SPEC["FN"])
    W = ti(x, z)
    if not light:
        return fit_orbit(x, W, nuis)[0]
    scale = np.ones(len(x))
    good = x[:, 10] > 0
    scale[good] = np.mean(x[good, 10]) / x[good, 10]
    i = 63.0
    for _ in range(6):
        B = np.sqrt(FM / (m2 * np.sin(i * RAD) ** 3))
        W0 = W * ((B - light * scale) / (B - light))[:, None]
        res = fit_orbit(x, W0, nuis)[0]
        i = res[3]
    return res


def tests(a):
    x = read(a, "FN")
    g = (x[:, 12, None] == np.unique(x[:, 12])[1:]).astype(float)
    col = x[:, 11].copy()
    col[col <= 0] = np.median(col[col > 0])
    c = (col - col.mean())[:, None]
    al = plate(x)[:, :2]
    v = waves(x[:, 0], G_PERIOD, 2)
    u = np.hstack((v * al[:, 0, None], v * al[:, 1, None]))
    return {
        "fixed": fit_case(x),
        "all": fit_case(read(a, "FN", True)),
        "floor": fit_case(read(a, "FN", floor=0.12)),
        "gates": fit_case(x, nuis=g),
        "colour": fit_case(x, nuis=np.hstack([c, c * x[:, 14, None], c * al])),
        "pulsation": fit_case(x, nuis=u),
        "F04": fit_case(x, 0.04),
        "F07": fit_case(x, 0.07),
        "F10": fit_case(x, 0.1),
        "combined": fit_case(x, 0.07, nuis=np.hstack((g, c, c * x[:, 14, None], c * al, u))),
    }


def infer(z, par_bias=0.0, m2=4.09):
    # Invert the measured G photocentre scale at the RV amplitude.
    plx = z[..., 1] - par_bias
    sini = np.sin(z[..., 3] * RAD)
    ratio = z[..., 2] * sini / (A1 * plx)
    B = np.sqrt(FM / (m2 * sini**3))
    return (1 - ratio) * B


def errors(x):
    W = phase(x, "FN")
    z = fit_case(x)
    J = np.empty((len(x), 3))
    for j in range(3):
        step = np.eye(6)[j + 2] * 1.0e-5
        J[:, j] = (shape(W, z + step) - shape(W, z - step)) / 2.0e-5
    D = np.column_stack([plate(x), J]) / x[:, 4, None]
    # Phase and shape fixed to the spectroscopic orbit.
    cov = np.linalg.inv(D.T @ D)[4:, 4:]
    jj = jack(x, fit_case)
    dd = jack(x, fit_case, np.cumsum(np.r_[0, np.diff(x[:, 0]) > 1]))
    return cov, jj, dd


def inject(x, grid, star, rng):
    # Add a rotating, flux-diluted displacement to each *real* comparison
    # star, retaining its own parallax, scan errors and astrophysical noise.
    from scipy.interpolate import interp1d

    t = x[:, 0]
    ph = star[:, 0] % G_PERIOD
    flux = star[:, 10] / np.mean(star[:, 10])
    phase_g = interp1d(np.r_[ph - G_PERIOD, ph, ph + G_PERIOD], np.tile(flux, 3))
    f = phase_g((t + rng.uniform(0, G_PERIOD)) % G_PERIOD)
    W = phase(x, "FN")
    out = []
    for inc in grid:
        for j in range(2):
            node = rng.uniform(0, 360)
            z = np.array([0, 0, 0.4, inc, node])
            # Perturb spectroscopic elements and include the varying light centre.
            p, e, w, tp = np.array(SPEC["FN"]) + rng.normal(size=4) * [0.06, 0.001, 0.21, 0.36]
            V = ti(x, elements(p, e, w, tp))
            y = x.copy()
            y[:, 3] += shape(V, z) * (0.40 - 0.07 / f) / 0.33
            r = fit_orbit(y, W)[0]
            out.append([inc, node, r[3] - inc, r[5], r[2]])
    return np.array(out)


def calibration(a, md):
    rng = np.random.default_rng(417996)
    star = read(a["FN"], "FN")
    controls = []
    trials = []
    for j, source in enumerate(md["controls"]):
        x = read(a[f"field{j}"], "FN")
        if len(x) < 16:
            controls.append([j, len(x), np.nan, np.nan, np.nan])
            continue
        W = phase(x, "FN")
        z = fit_orbit(x, W)[0]
        controls.append([j, len(x), z[5], z[0], scan(x)[1]])
        trials.append(inject(x, [55, 63, 75, 90, 105, 117, 125], star, rng))
    return np.array(controls), np.vstack(trials)


def signs(x):
    # Two linear projections, nuisance plate re-fitted for each sign pattern.
    # Whole semesters change sign together. Global reversal gives the same power.
    labels, idx = np.unique(groups(x[:, 0]), return_inverse=True)
    r, W, _ = linear(x, phase(x, "FN"))
    flips = 1.0 - 2 * ((np.arange(2 ** (len(labels) - 1))[:, None] >> idx[None, :]) & 1)
    gain = np.sum(((flips * r) @ np.linalg.qr(W)[0]) ** 2, axis=1)
    return np.array([len(gain), np.sum(gain >= gain[0] - 1.0e-7), gain[0], max(gain[1:])])


def perturb(x):
    base = np.array(SPEC["FN"])
    step = np.array([0.06, 0.001, 0.21, 0.36])
    diff = []
    for h in np.diag(step):
        diff.append(
            (fit_case(x, z=elements(*(base + h))) - fit_case(x, z=elements(*(base - h)))) / 2
        )
    return np.linalg.norm(diff, axis=0)


def spread(x, bias):
    cov, _, _ = errors(x)
    z = fit_case(x)
    rng = np.random.default_rng(561454)
    noise = rng.multivariate_normal(np.zeros(4), cov, size=100000)
    draws = z + np.pad(noise, ((0, 0), (1, 1)))
    draws[:, 3] += rng.normal(size=len(draws)) * perturb(x)[3]
    idx = draws[:, 3]
    func = FM + 0.0017 * rng.normal(size=len(idx))
    # Scatter about the DEB relation. No distribution is assigned to reddening.
    logdev = 0.037 * rng.normal(size=len(idx))
    dT = rng.normal(size=len(idx))
    parts = {}
    parts["tilt only"] = masses(idx)
    parts["calibration only"] = masses(z[3], 4.09 * 10**logdev)
    for T, sig in [(15391, 629), (14535, 500)]:
        m2 = 10 ** (-5.92 + 1.56 * np.log10(T + dT * sig) + logdev)
        parts[f"mass {T}"] = masses(idx, m2, func)
        for off in [-4.34, 4.34]:
            parts[f"mass {T} {off}"] = masses(idx + off, m2, func)
    parts["light raw"] = infer(draws)
    parts["light corrected"] = infer(draws, bias)
    parts["K2"] = 21.908 * masses(idx, 4.09, func) / 4.09
    return {k: np.percentile(v, [16, 50, 84]) for k, v in parts.items()}


def forecast(x, beta, correction=0.060009, m2=4.09):
    # The ellipse uses the published P, e and periastron time, but no K or f(M).
    # Four free TI constants leave the apparent ellipse orientation unrestricted.
    # (a_rel in AU)^3 = M_tot * P_yr^2, and a_ph=a1-beta*a_rel.
    from scipy.optimize import brentq

    _, plx, a, inc = orient(x, elements(*SPEC["FN"]))
    p, e = SPEC["FN"][:2]
    aph = a / (plx + correction)
    arel = brentq(lambda u: m2 * (p / 365.25) ** 2 / u**2 - aph - beta * u, 0.05, 100)
    return (aph + beta * arel) * np.sin(inc * RAD) * TAU * AU / (p * np.sqrt(1 - e**2))


def predict_rv(rv):
    # Whole-semester, held-out velocity forecasts. No fitted orbital term.
    t, y, s = rv.T
    err = np.hypot(s, 1)
    A = np.column_stack([np.ones(len(t)), waves(t, 5.32417, 4)])
    H = rvterms(t)[:, 0] * 21.908
    ids = groups(t)
    out = []
    for signal in (H, np.zeros_like(t), -H):
        pred = np.empty_like(t)
        for j in np.unique(ids):
            keep = ids != j
            z = np.linalg.lstsq(A[keep] / err[keep, None], ((y - signal) / err)[keep], rcond=None)
            assert z[2] == A.shape[1]
            pred[~keep] = signal[~keep] + A[~keep] @ z[0]
        out.append(pred)
    return np.array(out)


def extrema(p=471.793425, e=0.218, angle=42.07, tp=2456407.87):
    # Opposite radial extrema on the 11th orbit after Shetye's reference.
    nu = RAD * (np.array([0.0, 180.0]) - angle)
    E = np.arctan2(np.sqrt(1 - e**2) * np.sin(nu), e + np.cos(nu))
    return tp + p * (11 + (E - e * np.sin(E)) / TAU)


def companion_speed(inc, primary):
    from scipy.optimize import brentq

    secondary = brentq(lambda m: masses(inc, m) - primary, 1.0, 10.0)
    return 21.908 * primary / secondary


def mass_budget(inc, sigma_inc, k2, goal=0.10):
    """First-order, two opposite extrema. Hold the primary elements fixed."""
    # q = M1/M2. M1 = f(M) q (1+q)^2 / sin(i)^3.
    q = k2 / 21.908
    tilt = 3 * sigma_inc * RAD / np.tan(inc * RAD)
    response = 1 + 2*q/(1+q)
    if abs(tilt) >= goal:
        return tilt, np.nan
    return tilt, np.sqrt(2*(goal**2 - tilt**2)) * k2 / response


def velocity_floor(packet):
    """Ideal Doppler information in one E140M spectrum, not a predicted ETC S/N."""
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import fftconvolve

    c = 299792.458
    dv = c / 91700
    w0, dx = packet["uv_grid"]
    bins = np.arange(1250, 1651, 25)
    # STIS IHB Table 13.15, blaze peak and perfect slit transmission.
    sensitivity = np.array([2.1, 2.6, 2.6, 2.4, 2., 1.7, 1.3, 0.93, 0.74]) * 1e11
    counts = 2480 * packet["uv_flux"] * np.interp(bins, bins[::2], sensitivity)
    lines = packet["uv_lines"] / 10000.
    # Eight points per detector pixel. Add the Gaussian resolution difference
    # between R=50,000 BOSZ and E140M, then integrate across each detector pixel.
    step = dv/8
    fine = np.arange(int((lines.shape[1]-1)*dx*c/dv)*8)*step
    w = w0*np.exp(fine/c).reshape(-1,8).mean(1)
    v = np.arange(lines.shape[1])*dx*c
    base = np.array([np.interp(fine, v, f) for f in lines])
    sigma = c*np.sqrt(45800.**-2 - 50000.**-2)/2.355
    base = gaussian_filter1d(base, sigma/step, axis=1)
    # Avoid resonance and possible interstellar lines. Apply the same mask to the full grid.
    avoid = [1260, 1302, 1305, 1335, 1394, 1403, 1527, 1548, 1551, 1608]
    keep = np.min(np.abs(w[:,None]-avoid), axis=1) > 2.5
    results = []
    for rotation in (0, 25, 50, 100, 150, 200):
        y = base
        if rotation:
            xi = np.arange(-int(rotation/step), int(rotation/step)+1)*step/rotation
            mu2 = np.maximum(0, 1-xi**2)
            kernel = 2*0.6*np.sqrt(mu2) + np.pi*0.4*mu2/2
            y = fftconvolve(y, (kernel/kernel.sum())[None,:], axes=1, mode="same")
        y = y.reshape(len(lines), -1, 8).mean(2)
        slope = np.gradient(y, dv, axis=1)
        info = np.zeros(len(lines))
        for center, weight in zip(bins, counts):
            band = abs(w-center)<12.5
            used = band & keep
            info += weight * np.sum(slope[:,used]**2/y[:,used], axis=1) / y[:,band].mean(1)
        results.append(1/np.sqrt(info))
    return counts, np.array(results)
