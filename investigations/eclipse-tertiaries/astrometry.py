"""Full-orbit geometry, out-of-sample sky predictions and the UV budget."""

import numpy as np
from geometry import AU, EPOCH, RAD, TAU, elements, fit, plate, projected, scan, sky, ti
from scipy.optimize import brentq, least_squares

CY = elements(1974.5, 0.526, 85.6, 58036, 85.6, 317, 7.87, 3.052)
XU = elements(5.39 * 365.25, 0.42, 1.48 / RAD, 48207)
VP = elements(5126.08, 0.4587, 202.55, 60860.6, 87.9, 4.6, 11.353, 2.4)


def inverse(x):
    return np.percentile(x[:, 10], 96) / x[:, 10] - 1.0


def sem(x):
    return np.floor((x[:, 0] - 57902.5) / 182.625)


def solve(x, z, h, extra=None):
    p, e, m, l = z
    W = ti(x, np.array([p, e, 0, m])) * (1 - l * h[:, None])
    if extra is not None:
        W = np.column_stack([W, extra])
    return fit(x, W)


def refine(x, start, h=None, extra=None, fixed=None, loss="linear"):
    if h is None:
        h = inverse(x)

    def par(a):
        return a if fixed is None else np.r_[a, fixed]

    bounds = ([300, 0.001, -100, -0.8], [12000, 0.95, 100, 1.0])
    n = 4 if fixed is None else 3

    def resid(a):
        return solve(x, par(a), h, extra)[2]

    f = least_squares(
        resid,
        start[:n],
        bounds=[v[:n] for v in bounds],
        loss=loss,
        ftol=1e-10,
        xtol=1e-10,
        max_nfev=220,
    )
    z = par(f.x)
    chi, b, r = solve(x, z, h, extra)
    vals, zz = physical(z, b)
    return np.r_[chi, vals], z, zz, r


def physical(z, b):
    U, S, V = np.linalg.svd(b[5:9].reshape(2, 2))
    a = S[0]
    ci = np.linalg.det(b[5:9].reshape(2, 2)) / a**2
    i = np.arccos(np.clip(ci, -1, 1))
    sign = -np.sign(U[1, 0])
    w = np.arctan2(-U[1, 0] * sign, U[0, 0] * sign)
    node = np.arctan2(V[0, 1] * sign, V[0, 0] * sign) % TAU
    p, e, m, l = z
    deproj = a * (1 + l) * np.sin(i) / b[4]
    K = deproj * TAU * AU / p / np.sqrt(1 - e**2)
    zz = np.array([p, e, w, m, i, node, K, b[4]])
    func = deproj**3 / (p / 365.25) ** 2
    mass = (
        brentq(lambda m: (m * np.sin(i)) ** 3 / (m + 1.4) ** 2 - func, 0, 1e15) if func > 0 else 0.0
    )
    frac = l / (1 + l) * mass / (mass + 1.4)
    return np.r_[
        p,
        e,
        EPOCH - ((m + np.pi) % TAU - np.pi) * p / TAU,
        w / RAD,
        i / RAD,
        node / RAD,
        b[4],
        a,
        l,
        deproj,
        mass,
        frac,
    ], zz


def forecast(x, z):
    pre = x[:, 0] < 57902.5
    A = plate(x) / x[:, 4, None]
    m = sky(x, z)
    m = np.vstack([np.zeros(len(x)), np.atleast_2d(m)])
    y = (x[None, :, 3] - m) / x[:, 4]
    b = y[:, pre] @ np.linalg.pinv(A[pre]).T
    r = y - b @ A.T
    sem = np.floor((x[:, 0] - 57902.5) / 182.625)
    loss = np.stack([np.sum(r[:, sem == g] ** 2, axis=1) for g in np.unique(sem[~pre])], axis=1)
    return loss, np.mean((r[:, ~pre] * x[~pre, 4]) ** 2, axis=1) ** 0.5, b, r


def accel(x):
    t = (x[:, 0] - EPOCH) / 365.25
    return plate(x)[:, :2] * t[:, None] ** 2 / 2


def fixed_terms(x):
    return plate(x)[:, :2] * inverse(x)[:, None]


def clockfit(x, ref):
    s = sky(x, ref)
    c, b, r = fit(x, s)
    return np.r_[
        fit(x)[0],
        fit(x, sub=s)[0],
        c,
        b[-1],
        np.sqrt(np.mean((r * x[:, 4]) ** 2)),
        fit(x, accel(x))[0],
        fit(x, np.c_[accel(x), fixed_terms(x)])[0],
    ]


def oldvp(x):
    from scipy.optimize import differential_evolution

    # Profile in the subspace orthogonal to position, motion, parallax and fixed blend.
    A = np.c_[plate(x), fixed_terms(x)] / x[:, 4, None]
    q = np.linalg.qr(A)[0]
    y = x[:, 3] / x[:, 4]
    r = y - q @ (q.T @ y)

    def model(z):
        P, e, m, w, inc, node = z
        zz = elements(P, e, w, EPOCH, inc, node)
        zz[3] = m
        return sky(x, zz) / projected(zz) / x[:, 4]

    def test(z):
        t = model(z)
        t -= q @ (q.T @ t)
        u = r - 2.3 * 2.93 * t
        return u @ u

    def li(z, dilution):
        a = 2.4 * 4.04 * model([5200.4, 0.31, TAU * (EPOCH - 61365.03) / 5200.4, 200.6, *z[:2]])
        b = 2.4 * 4.94 * model([15099.0, 0.60, TAU * (EPOCH - 68204.31) / 15099.0, 232.1, *z[2:]])
        # Sensitivity to common, flux-dependent dilution. Not a dynamical quadruple fit.
        t = (a + b) * (1 - dilution * (1 + inverse(x)))
        t -= q @ (q.T @ t)
        return (r - t) @ (r - t)

    one = [(15, 165), (0, 360)]
    qian = differential_evolution(
        test,
        [(5.3 * 365.25, 5.65 * 365.25), (0.29, 0.61), (-np.pi, np.pi), (-82, -44), *one],
        seed=314,
        popsize=8,
        tol=1.0e-5,
    )
    fits = [
        differential_evolution(li, one * 2, args=(dilution,), seed=121, popsize=9, tol=1.0e-5)
        for dilution in (0.0, 0.15, 0.30)
    ]
    return r @ r, qian.fun, qian.x, fits[0].fun, fits[0].x, [a.fun for a in fits[1:]]


def control(x, z):
    # Unscreened field noise, also with physically projected signals on each field's own visits.
    s = sky(x, z)
    w = x[:, 4]
    A = plate(x) / w[:, None]
    b = s / w
    res = b - A @ np.linalg.lstsq(A, b, rcond=None)[0]
    chi0 = fit(x)[0]
    c, v, r = fit(x, s)
    err = max(1, np.sqrt(c / (len(r) - 6))) / np.linalg.norm(res)
    return np.array(
        [len(x), chi0, chi0 - c, v[-1], err, (v[-1] / err) ** 2, v[-1] + 1, (v[-1] + 1) / err]
    )


def compare_fit(x):
    # Start independently of either timing estimate. Scan in frequency, then try
    # distinct eccentric solutions including the long-period edge.
    P = scan(x)[0]
    runs = [
        refine(x, [p, 0.32, m, 0.0])
        for p in (P, 365.25, 800.0, 2600.0, 3500.0)
        for m in (0.0, 2.0, 4.0)
    ]
    return min(runs, key=lambda r: r[0][0])


def errors(x, z, h):
    # Propagate all free orbital and plate coefficients through the nonlinear transform.

    def full(a):
        p, e, m, l = a[:4]
        return (np.c_[plate(x), ti(x, np.array([p, e, 0, m])) * (1 - l * h[:, None])] @ a[4:]) / x[
            :, 4
        ]

    a = np.r_[z, solve(x, z, h)[1]]
    delta = np.diag(np.maximum(1.0, abs(a)) * 1.0e-5)
    J = np.column_stack([(full(a + d) - full(a - d)) / (2 * d[j]) for j, d in enumerate(delta)])
    V = np.linalg.inv(J.T @ J)
    vals = []
    for row in np.linalg.cholesky(V).T:
        vals.append(
            (
                physical(a[:4] + row[:4], a[4:] + row[4:])[0]
                - physical(a[:4] - row[:4], a[4:] - row[4:])[0]
            )
            / 2
        )
    formal = np.linalg.norm(vals, axis=0)
    keep = sem(x)
    jk = np.array([refine(x[keep != i], z, h[keep != i])[0][1:] for i in np.unique(keep)])
    jack = np.sqrt((len(jk) - 1) * jk.var(axis=0))
    return formal, jack, jk.min(axis=0), jk.max(axis=0)


def nuisance(x, z):
    # Independent local refits, including the dark null with the SAME nuisance basis.
    h = inverse(x)
    color = x[:, 11].copy()
    color[color == 0] = np.median(color[color > 0])
    gate = x[:, 12]
    phase = TAU * (x[:, 0] - 58124.03145) / 0.380167
    n, e = plate(x)[:, :2].T
    extras = {
        "plain": None,
        "scan": np.c_[n * n - e * e, 2 * n * e],
        "gate": np.column_stack([np.ones(len(x)), gate == 0, (gate > 0) & (gate < 11), gate == 11]),
        "color": np.c_[color - color.mean(), h],
        "inner": np.c_[np.sin(phase) * n, np.sin(phase) * e, np.cos(phase) * n, np.cos(phase) * e],
    }
    out = {}
    for name, B in extras.items():
        v = refine(x, z, h, B)[0]
        dark = refine(x, z, h, B, fixed=0.0)[0][0]
        out[name] = [v[0], dark, dark - v[0], v[-1]]
    return out


def fake(x, z, zz, controls):
    # Preserve each comparison's sky residuals, project Gaia's catalog orbit
    # onto its actual scans and resample flux states from CY. Repeat with no light.
    rng = np.random.default_rng(8611)
    out = []
    for c in controls:
        a = c.copy()
        a[:, 10] = rng.choice(x[:, 10], len(c))
        f = inverse(a)
        curve = sky(a, zz)
        row = []
        for alpha in (0.0, 0.20345733311582265):
            a[:, 3] = (
                c[:, 3] + (zz[7] - fit(c)[1][4]) * c[:, 2] + curve * (1 - alpha * 360926 / a[:, 10])
            )
            q = refine(a, z, f)[0]
            c0 = refine(a, z, f, fixed=0.0)[0][0]
            row.extend([q[9], (c0 - q[0]) / max(1, q[0] / (len(c) - 13))])
        out.append(row)
    return np.array(out)


def catalog():
    c = elements(
        1942.36399868,
        0.404043069,
        273.80973691,
        EPOCH + 153.39804556,
        83.15035754,
        95.9628373,
        1,
        3.06196991,
    )
    c[6] *= 3.88603877 * np.sin(c[4]) / c[7] / projected(c)
    return c


def contaminant(x, z):
    # With fixed stray flux f at F96, the binary suffers (1-f F96/F)
    # attenuation. Thus lambda=f/(1-f). The fixed vector coefficient is f*r.
    h = inverse(x)
    terms = plate(x)[:, :2] * h[:, None]
    v, u, _, _ = refine(x, z, h, terms)
    _, b, _ = solve(x, u, h, terms)
    f = u[3] / (1 + u[3])
    return v[0], f, np.linalg.norm(b[-2:]) / f


def season_test(x, z, points=False, blend=False):
    # Leave each *whole* half-year out. Nuisance plate is predicted, never refit on the held-out season.
    g = sem(x)
    h = inverse(x)
    xy = np.empty((len(x), 2))
    out = []
    for j in np.unique(g):
        a = g != j
        row = []
        terms = plate(x)[:, :2] * h[:, None] if blend else np.empty((len(x), 0))
        for fixed in (None, 0.0):
            v, u, _, _ = refine(x[a], z, h[a], terms[a], fixed=fixed)
            _, b, _ = solve(x[a], u, h[a], terms[a])
            p, e, m, l = u
            M = ti(x[~a], np.array([p, e, 0, m])) * (1 - l * h[~a, None])
            r = (x[~a, 3] - np.c_[plate(x[~a]), M, terms[~a]] @ b) / x[~a, 4]
            xy[~a, len(row)] = r * x[~a, 4]
            row.append(r @ r)
        out.append([j, (~a).sum(), *row])
    return xy if points else np.array(out)


def scramble(x, z):
    # Local calibration conditional on a fitted orbit. Cyclic permutations keep
    # consecutive fluxes together. Full refit for each.
    h = inverse(x)
    n = refine(x, z, h, fixed=0.0)[0][0]
    return np.array([n - refine(x, z, np.roll(h, i))[0][0] for i in range(len(x))])


def luminosity(x, z, d):
    # z is the free fit [P,e,M,lambda]. F3 = B * lambda/(1+lambda) * F96.
    b = solve(x, z, inverse(x))[1]
    v, q = physical(z, b)
    vmax = np.percentile(x[:, 10], 96)
    dm = 10 - 5 * np.log10(q[7])
    g0 = d["zp"] - 2.5 * np.log10(vmax)
    rows = []
    for m in (1.1, 1.4, 1.7):
        f = projected(q) ** 3 / (q[0] / 365.25) ** 2
        mc = brentq(lambda t: (t * np.sin(q[4])) ** 3 / (t + m) ** 2 - f, 0.0, 10.0)
        frac = mc / (mc + m) * z[3] / (1 + z[3])
        G = g0 - 2.5 * np.log10(frac)
        rows.append([m, mc, frac, G, G - dm])
    # Stress test: all GALEX flux plus 0.2 mag assigned to a WD,
    # 2 mag of UV attenuation and zero optical attenuation.
    limit = d["uv"]["nuv_mag"] - 0.2 - dm - 2.0
    wd = []
    for k, grid in d["wd"].items():
        t, g, n = np.array(grid).T
        # Both grids brighten monotonically above 10 kK.
        assert np.all(np.diff(n) < 0) and np.all(np.diff(g) < 0)
        faint = np.interp(limit, n[::-1], g[::-1])
        mg = rows[1][-1]
        wd.append(
            [
                float(k[:4]),
                float("hydrogen" in k),
                faint,
                10 ** (-0.4 * (faint + dm - g0)),
                np.interp(mg, g[::-1], t[::-1]) if g.min() <= mg else 0,
                np.interp(mg, g[::-1], n[::-1]) + dm + 2 if g.min() <= mg else 0,
            ]
        )
    return np.array(rows), np.array(wd)


def physical_profiles(x, z, d, floor=0.045):
    """Fit physical light budgets to the same corrected scans at Xu's timing period."""
    x = x.copy()
    x[:, 4] = np.sqrt(x[:, 4]**2 - 0.045**2 + floor**2)
    a, h = plate(x), 1 + inverse(x)
    Q = np.linalg.qr(a[:, :4] / x[:, 4, None])[0]
    g0 = d["zp"] - 2.5*np.log10(np.percentile(x[:, 10], 96))
    # Pecaut & Mamajek dwarf table, v2022.04.16, M3.5V–K0V (mass and absolute G).
    masses = [0.27,0.37,0.40,0.44,0.47,0.50,0.54,0.57,0.59,0.62,0.64,0.69,0.70,0.73,0.78,0.82,0.86,0.88]
    mags = [10.87,10.05,9.67,9.29,8.98,8.82,8.44,8.16,8.03,7.74,7.57,7.02,6.83,6.53,6.20,5.83,5.65,5.553]
    tracks = [np.asarray(g).T for g in {**d["wd"], **d["wd_extra"]}.values()]

    for _, g, nuv in tracks:
        assert np.all(np.diff(nuv) < 0) and np.all(np.diff(g) < 0)

    # Free light with the period held fixed. Eliminate the other linear terms.
    def free(p):
        return solve(x, np.r_[XU[0], p], h - 1)[2]

    fit0 = least_squares(free, z[1:], x_scale="jac", bounds=([0.001,-100,-0.8], [0.95,100,1]))
    assert fit0.success
    zz = np.r_[XU[0], fit0.x]
    base, b, _ = solve(x, zz, h - 1)
    _, orb = physical(zz, b)

    def run(kind, rescale, ag=0):
        def residual(p, details=False):
            e, w, m, inc, node, companion, plx = p
            dm = 10 - 5*np.log10(plx)
            if kind == "WD":
                # Deliberately grant the largest optically allowed light over
                # all tested temperatures, masses and atmospheres at this distance.
                limit = d["uv"]["nuv_mag"] - 0.2 - dm - 2
                mg = min(np.interp(limit, nuv[::-1], g[::-1]) for _, g, nuv in tracks)
            else:
                mg = np.interp(companion, masses, mags) + ag
            light = 10**(-0.4*(mg + dm - g0))
            inner = 1.4 * (2.97/plx)**3 * (1-light)**1.5 if rescale else 1.4
            total = inner + companion
            ax = (total * (XU[0]/365.25)**2)**(1/3)
            k = ax * np.sin(inc)*TAU*AU/(XU[0]*np.sqrt(1-e*e))
            separation = sky(x, np.r_[XU[0], p[:5], k, plx])
            model = separation * (companion/total - light*h)
            r = (x[:, 3] - plx*a[:, 4] - model) / x[:, 4]
            r -= Q @ (Q.T @ r)
            if details:
                return [r@r - base, inner, companion, light]
            return r

        bounds = ([0.05,-10,-100,0.4,-10,0.27,2.7], [0.86,10,100,2.7,10,0.88,3.4])
        fits = [least_squares(residual, np.r_[orb[1:6], mc, orb[7]], bounds=bounds,
                              x_scale="jac", ftol=1e-10, xtol=1e-11)
                for mc in (0.45, 0.55, 0.64, 0.70, 0.78)]
        assert all(s.success for s in fits)
        return residual(min(fits, key=lambda f: f.cost).x, True)

    # Reinterpret the free-light orbit with Xu's luminosity normalization.
    frac = 0.
    for _ in range(10):
        inner = 1.4*(2.97/orb[7])**3*(1-frac)**1.5
        func = projected(orb)**3 / (orb[0]/365.25)**2
        companion = brentq(lambda t: (t*np.sin(orb[4]))**3/(t+inner)**2-func, 0, 10)
        frac = companion/(companion+inner) * zz[3]/(1+zz[3])
    abs_g = g0 - 2.5*np.log10(frac) - 10 + 5*np.log10(orb[7])
    return (np.array([base, inner, companion, frac, abs_g, np.interp(companion, masses, mags)]),
            np.array([run(kind, scale, ag) for scale in (False, True)
                      for kind, ag in [("WD", 0), ("MS", 0), ("MS", 0.3)]]))
