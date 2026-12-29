"""Projected orbit, injection and light-fraction tests. All angles in degrees."""

import numpy as np
from scipy.stats import chi2
from sky import (
    EPOCH,
    LIGHT_AU,
    RAD,
    A,
    des,
    fit_orbit,
    linear,
    plate,
    select,
    unique_visits,
)


def season(t):
    return np.floor((t - EPOCH) / 182.625).astype(int)


def jack(y):
    return np.std(y, axis=0) * np.sqrt(len(y) - 1)


def catalogue(meta, kind):
    row = next(
        o
        for o in meta["catalogue"]["nss_two_body_orbit"]
        if o["source_id"] == meta["ids"]["HD"] and o["solution_type"] == kind
    )
    return (row["period"], row["eccentricity"], row["arg_periastron"], EPOCH + row["t_periastron"])


def coefficients(node, inc):
    c = np.cos(np.asarray(inc) * RAD)
    u, v = np.cos(node * RAD), np.sin(node * RAD)
    return np.stack(np.broadcast_arrays(u, v, -v * c, u * c), axis=-1)


def bound(x, spec=A, nuis=None):
    # Four unconstrained orbital coordinates cover both poles, all nodes,
    # and any argument of periastron. Project out the full plate incl. parallax.
    r, W, b = linear(x, des(x, spec), nuis)
    k = np.linalg.lstsq(W, r, rcond=None)[0]
    a = np.linalg.norm(k.reshape(2, 2), 2)
    s = np.linalg.svd(W, compute_uv=False)[-1]
    # Simultaneous Gaussian ellipsoid for parallax and four orbit coefficients.
    # Spectral norm <= Frobenius norm, hence this upper bound at ANY orientation.
    rad = np.sqrt(chi2.ppf(0.95, 5))
    upper = a + rad / s
    X = np.c_[plate(x), des(x, spec)]
    if nuis is not None:
        X = np.c_[X, nuis]
    sigma_pi = np.linalg.norm(np.linalg.pinv(X / x[:, 4, None])[4])
    pi = b[4, 0] - b[4, 1:] @ k
    return np.array([a, s, upper, pi, pi - rad * sigma_pi, np.sum((r - W @ k) ** 2)])


def spec_of(p):
    return (*p[:3], p[3] + 57000)


def stress(x, preds, rival=None, acc=False):
    from sky import quad

    nuisance = []
    if rival is not None:
        nuisance.append(des(x, rival))
    if acc:
        nuisance.append(quad(x))
    Z = np.column_stack(nuisance) if nuisance else None
    out = []
    for p in preds:
        a, s, u, pi, low, chi = bound(x, spec_of(p), Z)
        proj = (p[4] + p[5]) / LIGHT_AU
        mass = proj**3 / (p[0] / 365.25) ** 2
        out.append([u, low, u / (low * proj), u / (low * proj) * (mass / 4) ** (1 / 3), chi])
    return np.asarray(out)


def atmosphere(grid, q=0.818, exact=False):
    # G photon count per bolometric luminosity at fixed temperature.
    # The temperature exponent only interpolates the published example.
    # At q=1 the interpolation reaches a twin. Never extrapolate the grid.
    ta = 9010.0
    tb = 7690.0 if exact else ta * q ** (np.log(7690 / 9010) / np.log(0.818))
    assert grid[:, 0].min() <= tb <= grid[:, 0].max()

    def gflux(t, logg):
        table = grid[grid[:, 1] == logg]
        return np.array([np.interp(t, table[:, 0], a) for a in table[:, 2:].T])

    ratio = 0.42 if exact else q**4.329
    flux = np.stack([ratio * gflux(tb, b) / gflux(ta, a) for a in [4.0, 4.5] for b in [4.0, 4.5]])
    beta = flux / (1 + flux)
    return np.r_[tb, ratio, q / (1 + q), beta[0, 0], beta.min(), beta.max()]


def local(x, spec=A):
    groups = season(x[:, 0])
    return np.stack(
        [fit_orbit(x[groups != g], des(x[groups != g], spec))[0] for g in np.unique(groups)]
    )


def empirical(a, controls, group=True, spec=A):
    rows = []
    for j, u in enumerate([a, *controls]):
        x = select(u)
        if group:
            x = unique_visits(x)
        y = fit_orbit(x, des(x, spec))[0]
        rows.append([len(u), len(x), y[5] + y[0], y[5], y[5] / (y[5] + y[0]), y[2], y[3]])
    return np.asarray(rows)


def residualize(x, data):
    u = np.linalg.qr(plate(x) / x[:, 4, None])[0]
    return data - (data @ u) @ u.T


def assess_noise(x, spec, noise, sizes, threshold):
    r, W, _ = linear(x, des(x, spec))
    noise = residualize(x, noise)
    proj = np.linalg.pinv(W).T
    rad = np.sqrt(chi2.ppf(0.95, 5)) / np.linalg.svd(W, compute_uv=False)[-1]
    nodes = np.arange(0.0, 360.0, 5.0)
    k = coefficients(np.tile(nodes, 3), np.repeat([32.0, 90.0, 148.0], len(nodes)))
    assert len(noise) % len(k) == 0
    add = np.tile(k, (len(noise) // len(k), 1))
    out = []
    for size in sizes:
        h = noise @ proj + size * add
        estimate = np.linalg.svd(h.reshape(-1, 2, 2), compute_uv=False)[:, 0]
        gain = np.sum((h @ W.T) ** 2, axis=1)
        # Upper screen uses all four free coefficients. The locked gain
        # cannot exceed this. The known-orientation test below is a lower bound.
        signals = add @ W.T
        locked = np.sum((h @ W.T) * signals, axis=1) ** 2 / np.sum(signals**2, axis=1)
        out.append(
            [
                size,
                len(estimate),
                np.median(estimate),
                np.sum(estimate + rad < size),
                np.sum(gain > 25),
                np.sum(locked > 25),
                np.min((locked > 25).reshape(-1, len(k)).mean(axis=0)),
                np.sum(
                    (locked > 25)
                    & (locked > threshold * np.sum((noise + size * signals) ** 2, axis=1))
                ),
            ]
        )
    return np.array(out)


def injections(x, controls, threshold, spec=A):
    # 72 nodes * 3 inclinations * 32 replicates at each scale.
    rng = np.random.default_rng(158485)
    n = 72 * 3 * 32
    y, Z, _ = linear(x, des(x, spec))
    r = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    groups = np.unique(season(x[:, 0]), return_inverse=True)[1]
    # Joint sign within each half year preserves correlated residual structure.
    flips = rng.choice([-1, 1], (n, max(groups) + 1))[:, groups]
    phase = rng.uniform(0, 2 * np.pi, (n, 1))
    jitter = 0.05 * np.cos(phase + 2 * np.pi * 17.792354 * x[:, 0]) / x[:, 4]
    noise = rng.normal(size=flips.shape) + r * flips + jitter
    sizes = [0.0, 0.15, 0.5, 1.0, 1.5, 2.0]
    added = assess_noise(x, spec, noise, sizes, threshold)
    # Keep every comparison including large real orbits. Apply injections
    # on the actual control scan schedules with their own residuals.
    field = []
    for u in controls:
        z = unique_visits(select(u))
        field.append(assess_noise(z, spec, np.tile(z[:, 3] / z[:, 4], (216, 1)), sizes, threshold))
    return added, np.array(field)


def flip_null(x, spec=A):
    # All semester flips of the single-star residual. May retain real signal.
    r, W, _ = linear(x, des(x, spec))
    groups = np.unique(season(x[:, 0]), return_inverse=True)[1]
    trials = np.arange(1 << (max(groups) + 1))
    rstar = residualize(x, r * (1.0 - 2 * ((trials[:, None] >> groups) & 1)))
    gain = np.sum((rstar @ np.linalg.qr(W)[0]) ** 2, axis=1)
    return len(gain), np.sum(gain >= 25), np.sum(gain >= gain[0] - 1.0e-8), gain[0]


def compare_basis(x, spec, short):
    # Cosines of principal angles after fitting the plate. Also measure
    # the cross-talk of the fitted signals at these particular orientations.
    r, W, _ = linear(x, des(x, spec))
    _, Z, _ = linear(x, des(x, short))
    L, R = np.linalg.qr(W)[0], np.linalg.qr(Z)[0]
    t, u = r @ L @ L.T, r @ R @ R.T
    return np.r_[
        np.linalg.svd(L.T @ R, compute_uv=False),
        np.sum((t @ R) ** 2) / (t @ t),
        np.sum((u @ L) ** 2) / (u @ u),
    ]


def profile(x, proj, frac, inc, spec=A, nuis=None):
    """Minimum chi2 for a_ph = parallax * proj * frac / sin(i).
    Fit the parallax jointly, never divided out of a noisy orbit estimate.
    """
    from scipy.optimize import minimize_scalar

    X = plate(x)
    H = X[:, :4]
    if nuis is not None:
        H = np.c_[H, nuis]
    Q = np.linalg.qr(H / x[:, 4, None])[0]
    m = np.c_[x[:, 3], X[:, 4], des(x, spec)] / x[:, 4, None]
    z = m - Q @ (Q.T @ m)
    G = z.T @ z

    def loss(node, return_pi=False):
        c = coefficients(np.asarray(node), inc) * frac * proj / np.sin(inc * RAD)
        k = np.concatenate([np.ones(c.shape[:-1] + (1,)), c], axis=-1)
        p = np.maximum(0, k @ G[1:, 0]) / np.sum((k @ G[1:, 1:]) * k, axis=-1)
        return p if return_pi else G[0, 0] - p * (k @ G[1:, 0])

    grid = np.arange(0.0, 360.0, 2.0)
    h = grid[np.argmin(loss(grid))]
    res = minimize_scalar(loss, bounds=(h - 2, h + 2), method="bounded")
    assert res.success
    return res.fun, res.x % 360, loss(res.x, True)


def decomposition(x, grid, q=0.818, mass=4.0, spec=A, nuis=None):
    # Compare the specified model with the better of the two poles.
    # Brightness sign is equivalent to a 180 degree rotation here.
    P = spec[0]
    proj = 435.5 / LIGHT_AU
    rel = (mass * (P / 365.25) ** 2) ** (1 / 3)
    inc = np.degrees(np.arcsin(proj / rel))
    atmosphere_data = atmosphere(grid, q, exact=np.isclose(q, 0.818, rtol=0, atol=1e-10))
    diff = abs(atmosphere_data[2] - atmosphere_data[3])
    score, node, pi, tilt = min(
        (*profile(x, proj, diff, i, spec, nuis), i) for i in (inc, 180.0 - inc)
    )
    return np.r_[atmosphere_data, rel, tilt, diff * rel * pi, score, node, pi]


def projected_example(x, m):
    # Compare all curves with the same single-star plate removed. Preserve
    # the parallax displacement required by the constrained physical model.
    X = plate(x) / x[:, 4, None]
    W = des(x) / x[:, 4, None]
    q = np.linalg.qr(X[:, :4])[0]
    signal = W @ (coefficients(m[10], m[7]) * m[8]) + X[:, 4] * m[11]
    y = x[:, 3] / x[:, 4]
    delta = y - signal
    residual = delta - q @ (q.T @ delta)
    np.testing.assert_allclose(residual @ residual, m[9], atol=0.001)
    return (linear(x, des(x))[0] - residual) * x[:, 4]


def envelope(x, preds, short=None, acc=False):
    # Keep each timing solution's delay ratio and bound together.
    t = stress(x, preds, short, acc)
    q = preds[:, 4] / preds[:, 5]
    mu = q / (1 + q)
    return np.c_[q, mu - t[:, 3], mu + t[:, 3]]


def ir_scale(q, beta):
    """Qualitative colour-curvature scaling anchored to Lv, not synthetic JWST flux."""
    from scipy.optimize import minimize_scalar

    def curvature(r, b):
        t = 9010 * r ** (np.log(7690 / 9010) / np.log(0.818))

        def normalized(l, temp):
            return np.expm1(14388 / (0.58 * temp)) / np.expm1(14388 / (l * temp))

        def ratio(l, temp):
            return ((1 - b) * normalized(l, 9010) + b * normalized(l, t)) / normalized(l, temp)

        optical = np.linspace(0.35, 1, 200)
        temp = minimize_scalar(
            lambda u: np.mean((ratio(optical, u) - 1) ** 2), bounds=(7000, 9500), method="bounded"
        ).x
        return ratio(np.array([3.0, 15.0]), temp) - 1

    return np.array([1.62, 2.53]) * curvature(q, beta) / curvature(0.818, 0.322)



def optical_table(rows, obs, metal=-0.25, gravity=4.2, spline=True):
    """Differential BOSZ model. Nothing beyond the optical is fitted."""
    from scipy.interpolate import CubicSpline
    from scipy.optimize import minimize_scalar

    selected = rows[rows[:, 0] == metal]
    temp = np.unique(selected[:, 2])
    lo, hi = np.split(selected[:, 3:], 2)
    flux = lo + (hi-lo)*(gravity-4.)/0.5
    interp = CubicSpline(np.log(temp), np.log(flux))

    def curve(t):
        assert temp[0] <= t <= temp[-1]
        if spline:
            a = np.exp(interp(np.log(t)))
        else:
            a = np.array([np.interp(t, temp, v) for v in flux.T])
        return a[1:]/a[0]  # Normalize each atmosphere by its Gaia G photons.

    ref = curve(8550)
    exponent = np.log(7690/9010)/np.log(0.818)

    def calc(t, q, beta):
        tb = t*q**exponent
        ratio = ((1-beta)*curve(t) + beta*curve(tb))/ref
        frac = ratio[:-2]/obs
        optical = frac[4:]
        norm = np.sum(optical)/np.sum(optical**2)
        res = 100*(frac*norm-1)
        return np.r_[t, tb, np.mean(res[4:]**2)**0.5,
                     np.mean(res[:4]**2)**0.5, 100*(ratio[-2:]*norm-1)]

    def free(q, beta):
        low = max(7500, 7500/q**exponent) + 0.001
        sol = minimize_scalar(lambda t: calc(t, q, beta)[2],
                              bounds=(low, 9749), method="bounded")
        assert sol.success
        return calc(sol.x, q, beta)

    cases = [(1, 0), (0.818, 0.322), (0.818, 0.42), (0.93, 0.44), (0.98, 0.49)]
    return np.vstack([calc(8550, 1, 0), calc(9010, 0.818, 0.322),
                      *[free(q, beta) for q, beta in cases]])


def infrared_difference(table):
    """Percent binary offset relative to the similarly refitted single star."""
    return 100*((100+table[3:, 4:])/(100+table[2, 4:])-1)


def velocity(t, spec):
    # The derivative of the positive path delay gives positive (red) velocity.
    from sky import elements, orbit

    u, v = orbit(t, elements(*spec))
    e, w = spec[1], spec[2] * RAD
    return u / (1 - e * (u * np.cos(w) + v * np.sin(w) + e)) + e * np.cos(w)


def regress(t, s, y, extra=None):
    H = np.c_[np.ones(len(t)), s]
    if extra is not None:
        H = np.c_[H, extra]

    def solve(k):
        return np.linalg.lstsq(H[k], y[k], rcond=None)[0]

    b = solve(slice(None))
    resid = y - H @ b
    err = np.sqrt(np.diag(np.linalg.inv(H.T @ H)) * (resid @ resid) / (len(y) - len(b)))
    lab = season(t)
    jk = jack(np.array([solve(lab != k) for k in np.unique(lab)]))
    return np.r_[b[0], b[1], err[1], jk[1], np.std(resid), b[2:]]


def rvchecks(rv, spec=A):
    t, y, _, bc, vb = rv[:, :5].T
    s = velocity(t, spec)
    annual = t * 2 * np.pi / 365.25
    return [
        regress(t, s, y),
        regress(t, s, y, bc),
        regress(t, s, y, np.c_[np.sin(annual), np.cos(annual)]),
        regress(t, s**2, vb),
        *[regress(t, s, v) for v in rv[:, 6:].T],
    ]
