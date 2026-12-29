"""Retrospective physical checks. Keep the frozen tests in tests.py separate."""

import numpy as np

from motion import (
    beta,
    calibrate,
    design,
    estimate,
    group,
    load,
    refine,
    residual,
    setup,
    signal,
)
from tests import SCENARIOS, compare, reserved, shift_null, split


def years(a):
    return (
        np.datetime64("1970-01-01") + (a["jd"] - 2440587.5).astype("timedelta64[D]")
    ).astype("datetime64[Y]").astype(int) + 1970


def jack(values):
    return np.std(values, axis=0) * np.sqrt(len(values) - 1)


def drop(D, x, y, b, block):
    return np.array(
        [
            estimate(D[block != g], x[block != g], y[block != g], b)[0]
            for g in np.unique(block)
        ]
    )


def light_laws(x, b, w):
    f = b / (1 - b)
    p = np.zeros_like(x)
    for _ in range(20):
        ratio = f * np.exp((2 * p * x - x * x) / (2 * w * w))
        p = x * ratio / (1 + ratio)
    return np.array([signal(x, 0, b, w), p, x * b / (1 + (x / w) ** 2) ** 1.35])


def alternatives(D, x, y, b):
    out = []
    dx = residual(D, x)
    for w in np.arange(40, 76):
        for k in (0.85, 1, 1.15):
            z = residual(D, (y - light_laws(x, k * b, w)).T)
            masses = -dx @ z / (dx @ dx)
            out.append(
                np.c_[
                    np.arange(3),
                    np.tile([w, k], (3, 1)),
                    masses,
                    np.mean((z + dx[:, None] * masses) ** 2, axis=0) ** 0.5,
                ]
            )
    return np.concatenate(out)


def outer(D, x, y, block, edge=105):
    """Allow different light terms in two inner bins. The last coefficient is minus displacement per mas."""
    j = np.digitize(abs(x), [55, edge])
    Z = np.c_[D, np.eye(3)[j] * x[:, None]]
    v = np.linalg.lstsq(Z, y, rcond=None)[0]
    jj = np.array(
        [
            np.linalg.lstsq(Z[block != g], y[block != g], rcond=None)[0][-3:]
            for g in np.unique(block)
        ]
    )
    return -v[-3:], jack(jj), np.bincount(j, minlength=3)


def reduced_mag(a):
    # Gaia is near L2. Approximate its heliocentric vector by Earth's
    # for this flux check only (<0.001 mag error at these distances).
    from erfa import epv00
    from motion import geometry
    sun_to_earth = epv00(2451545., a["jd"]-2451545.)[0]["p"]
    axes = geometry(np.c_[a["ra"],a["dec"]])
    los = np.cross(axes[:,0],axes[:,1])
    r = np.linalg.norm(sun_to_earth + a["delta"][:,None]*los,axis=1)
    return a["g_mag"] - 5*np.log10(a["delta"]*r/45**2)


def gap(a, x):
    m = reduced_mag(a)
    assert np.isfinite(m).all()

    def difference(u):
        return np.mean(m[u & (np.abs(x) >= 105)]) - np.mean(m[u & (np.abs(x) < 55)])

    def error(z):
        return jack([difference(z != i) for i in np.unique(z)])

    return [difference(np.ones(len(m), bool)), error(group(a["jd"])), error(years(a))]


def gmag(a, x):
    # G repeats across CCDs. Use one observation per transit. Include phase, sky distance.
    m = reduced_mag(a)
    ok = np.isfinite(m)
    Q = np.column_stack([np.ones(len(m)), a["phase_angle"]])
    u = 1 - np.exp(-0.5 * (x / 55) ** 2)
    G = np.column_stack([Q, u])
    coeff = np.linalg.lstsq(G[ok], m[ok], rcond=None)[0]

    def jk(block):
        return jack(
            [
                np.linalg.lstsq(G[ok & (block != i)], m[ok & (block != i)], rcond=None)[
                    0
                ][-1]
                for i in np.unique(block[ok])
            ]
        )

    return np.array(
        [
            sum(ok),
            coeff[-1],
            jk(group(a["jd"])),
            jk(years(a)),
            np.corrcoef(m[ok], abs(x[ok]))[0, 1],
        ]
    )


def exact_geometry_trial(D, x, y, b, block, seed):
    """Systematic bias over actual scan geometry plus date-wise residual signs."""
    rng = np.random.default_rng(seed)
    nb = block[-1] + 1
    noise = estimate(D, x, y, b)[2]
    s = rng.choice([-1, 1], size=(nb, 4096))[block]
    # Block leave-out prediction errors to account for leverage.
    A = np.c_[D, -x]
    H = A @ np.linalg.pinv(A)
    for g in range(nb):
        m = block == g
        noise[m] = np.linalg.solve(np.eye(sum(m)) - H[np.ix_(m, m)], noise[m])
    # True light curves span varying widths and contrasts, no frozen response injected.
    w = rng.uniform(40, 75, 4096)
    light = rng.uniform(0.85, 1.15, 4096) * b
    templates = light_laws(x[:, None], light, w)
    t = np.arange(len(w))
    light_bias = templates[1 + t % 2, :, t].T - signal(x[:, None], 0, b, 55)
    dx = residual(D, x)
    return np.percentile(
        -dx @ (light_bias + noise[:, None] * s) / (dx @ dx), [5, 50, 95]
    )


def summary(n, table, full=False, *, clean=True):
    a = load(n, clean=clean)
    ph, chi = refine(table, n)
    D, x, y = setup(a, n, ph)
    b = beta(n)
    B, rms, gain, grav = compare(D, x, y, b)
    y0 = residual(D, y)
    u = split(a)
    year = years(a)
    blocks = group(a["jd"])
    L = alternatives(D, x, y, b)
    yr = drop(D, x, y, b, year)
    dt = drop(D, x, y, b, blocks)
    pred = residual(D[~u], signal(x[~u], estimate(D[u], x[u], y[u], b)[0], b, 55))
    result = {
        "phase": [ph, chi],
        "scans": [len(a), blocks[-1] + 1, sum(u)],
        "reserve": reserved(a, n, ph),
        "late": compare(D[~u], x[~u], y[~u], b)[:2],
        "pred": pred,
        "fixed": [B, rms, np.mean(y0 * y0) ** 0.5, gain, grav, gain / np.mean(y0 * y0)],
        "profiled": calibrate(D, x, y, b),
        "dropyear": [min(yr), max(yr), jack(yr)],
        "dropdate": [min(dt), max(dt), jack(dt)],
        "mass_range": [np.percentile(L[L[:, 0] == i, 3], [0, 100]) for i in range(3)],
        "extreme": [estimate(D, x, y, b, w)[:2] for w in [1e-5, 1e8]],
        "phase_test": [
            estimate(D, setup(a, n, k)[1], y, b)[:2] for k in [ph - 3, ph + 3, 0]
        ],
        "outer": outer(D, x, y, blocks),
        "edge": np.array(
            [outer(D, x, y, blocks, j)[0][-1] for j in [85, 95, 115, 125]]
        ),
        "outer_season": outer(D, x, y, year)[1],
        "gmag": gmag(a, x),
        "injection": exact_geometry_trial(D, x, y, b, blocks, n),
    }
    for key, ct in [("clean", "nclean"), ("accepted", "kept")]:
        v = a[ct] >= 3
        result[key] = [sum(v), *estimate(D[v], x[v], a[key][v], b)[:2]]
    co = np.c_[a["ra"], a["dec"], a["delta"]]
    d = design(a["jd"], co, np.deg2rad(a["position_angle_scan"]), curved=False)
    result["linear"] = estimate(d, x, y, b)[:2]
    # Allow width to leave the calibration range. Profile every proposed q over the same grid.
    widths = np.arange(20, 161)
    err = residual(D, y[:, None] - signal(x[:, None], 0, b, widths))
    proj = residual(D, x)[:, None]
    result["rivals"] = []
    for q in [0, *SCENARIOS[n]]:
        score = np.mean((err + q / (1 + q) * proj) ** 2, axis=0)
        j = score.argmin()
        result["rivals"].append([q, widths[j], np.sqrt(score[j]), np.sqrt(score[35])])
    result.update(extra(a, D, x, y, b, blocks, u))
    # The mass-free null permits arbitrary nonnegative moonward shifts
    # per separation bin. It is stronger than imposing one fixed light law.
    from scipy.optimize import nnls
    L = np.eye(3)[np.digitize(abs(x), [55,105])] * x[:,None]
    Z = residual(D,L)
    result["sign_rss"] = [nnls(Z,y0)[1]**2, residual(Z,y0) @ residual(Z,y0)]
    result["arc"] = np.ptp(a["jd"])
    if n == 174567:
        edge = np.mean(abs(x)[abs(x)>=105])
        radius = 370 * 206264806.247 / (149597870.7*np.median(a["delta"]))
        # Surface brightness redistribution on a uniform circular disk.
        # A two-tone hemisphere has mean x = 4R/(3pi). A crescent can do
        # more, so do not turn the hemisphere into an absolute constraint.
        shift = edge * result["outer"][0][-1]
        result["albedo"] = [edge,radius,shift,shift/radius,4*radius/(3*np.pi)]
    if full:
        result["scramble"] = shift_null(a, n, ph)
    return result


def peak(x, b, w=90):
    """Holl et al. (2023) Eq. 6 regimes, two Gaussian peaks, offset from primary."""
    dx = light_laws(x, b, w)[1]
    t = np.abs(x) / w
    return np.where(t <= 0.1, b * x, np.where(t <= 3 - b / (1 - b), dx, 0.0))


def mass_balance(D, x, y):
    """Partial identification. Cancel six columns without letting moonlight change sign."""
    from scipy.optimize import minimize

    A = np.c_[D, -x / 100] * -np.sign(x)[:, None]
    goal = np.r_[np.zeros(D.shape[1]), 1.0]
    fit = minimize(
        lambda w: w @ w,
        np.ones(len(x)) / len(x),
        jac=lambda w: 2 * w,
        constraints={
            "type": "eq",
            "fun": lambda w: A.T @ w - goal,
            "jac": lambda w: A.T,
        },
        bounds=[(0, None)] * len(x),
        tol=1e-11,
        method="SLSQP",
        options={"maxiter": 200},
    )
    if not fit.success:
        return np.nan
    weights = fit.x / 100
    np.testing.assert_allclose(A.T @ fit.x, goal, atol=1e-7)
    return weights @ (-np.sign(x) * y)


def extra(a, D, x, y, b, blocks, u):
    g = peak(x, b)
    mass, rms, _ = estimate(D, x, y - g, 0)
    d = np.deg2rad(a["position_angle_scan"])
    Q = np.c_[D, np.cos(2 * d), np.sin(2 * d), np.cos(3 * d), np.sin(3 * d)]
    ytest = residual(D[~u], y[~u])
    pred = residual(D[~u], signal(x[~u], estimate(D[u], x[u], y[u], b)[0], b, 55))
    coef = np.linalg.lstsq(np.c_[D, -x, signal(x, 0, 1, 55)], y, rcond=None)[0]
    out = {
        "holl": [mass, rms],
        "angle": [np.mean(residual(Q, y) ** 2) ** 0.5, *estimate(Q, x, y, b)[:2]],
        "validate_rms": np.sqrt(
            np.mean(np.asarray([ytest, ytest - pred]) ** 2, axis=1)
        ),
        "free": coef[-2:],
    }
    if a["mp"][0] == 174567:
        out["mag_gap"] = gap(a, x)
        # Undefined deletions count as failures rather than contributing a zero.
        for cut in (0, 70, 90, 100, 105, 110, 120):
            m = np.abs(x) >= cut
            bound = mass_balance(D[m], x[m], y[m])
            leave = [
                mass_balance(D[v], x[v], y[v])
                for k in np.unique(blocks)
                if (v := m & (blocks != k)).any()
            ]
            out["bound" + str(cut)] = [bound, jack(leave), np.isfinite(leave).sum()]
    return out
