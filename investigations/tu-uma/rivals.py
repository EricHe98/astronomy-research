"""Retrospective checks on the independent mass and timing assumptions."""

import numpy as np, pandas as pd
from sky import read, ROOT, YEAR, REF, phi, plate, xy, noise
from motion import Orbit, combined, L1, L2, functions, sini, companion
from forecast import blocks, fit_at, jk
from pulse import phase, delays


def unrestricted(d, u, orb=L2, **kw):
    # Keep only period, periastron time and e. Free the timing amplitude
    # and orientation. Row vectors map the eccentric ellipse to east/north.
    a, y, w = combined(d, u, **kw)
    z = d if u is None else pd.concat([d, u])
    t = z.mjd.values
    X, Y = xy(t, orb[0], orb[1], 2 * np.pi * (REF - orb[2]) / orb[0]).T
    p = phi(z)
    A = np.c_[X[:, None] * p, Y[:, None] * p]
    if u is not None:
        A = np.vstack((A, np.zeros((4, 4))))
    T = np.c_[a, A] / w[:, None]
    b = np.linalg.lstsq(T, y / w, rcond=None)[0]
    r = y / w - T @ b
    h = b[-4:].reshape((2, 2))
    U, v, V = np.linalg.svd(h)
    axis = v[0]
    angle = np.degrees(np.arccos(np.clip(-np.linalg.det(h) / axis**2, -1, 1)))
    omega = np.rad2deg(np.arctan2(*U[:, 1])) % 180
    proj = np.sqrt(v[0] ** 2 - v[1] ** 2) / b[4]
    var = orb.copy()
    var[4] = proj
    m2 = companion(np.deg2rad(angle), 0.6, var)
    return np.array([r @ r, axis, b[4], angle, omega, proj, m2])


def read_inputs(mode="al"):
    d = read("target", mode)
    u = pd.read_csv(ROOT / "hip.csv")
    variability = pd.read_csv(ROOT / "variability.csv", dtype={"transit_id": str})
    return d.merge(variability, on="transit_id", validate="1:1"), u[u.accepted]


def radial(t, orbit=L2):
    p, e, t0, w, a = orbit
    x, y = xy(t, p, e, 2 * np.pi * (REF - t0) / p).T
    k = (2 * np.pi * a / p) * (149597870.7 / 86400) / np.sqrt(1 - e * e)
    om = np.deg2rad(w)
    return k * ((x * np.cos(om) - y * np.sin(om)) / np.hypot(x, y) + e * np.cos(om))


def rvs(h=3, orb=L2):
    from pulse import design

    rv = pd.read_csv(ROOT / "variability.csv").dropna(subset=["radial_velocity"])
    t = rv.rv_time.values
    # TCB minus TDB and TT minus UTC, ignoring a few seconds of HJD vs BJD.
    t = t - 1.550519768e-8 * (t - 43144.0003725) - 68.184 / 86400
    v = rv.radial_velocity.values
    w = np.hypot(rv.radial_velocity_error.values, 2.0)
    expected = radial(t, orb)
    a = design(phase(t - delays(t, orb)) % 1, h) / w[:, None]
    y = v / w

    def resid(x):
        return x - a @ np.linalg.lstsq(a, x, rcond=None)[0]

    r = resid(y)
    m = resid((expected - expected.mean()) / w)
    scale = r @ m / (m @ m)
    return np.array(
        [
            len(t),
            np.ptp(expected),
            r @ r,
            (r - m) @ (r - m),
            scale,
            np.sqrt(
                ((r - scale * m) @ (r - scale * m))
                / (len(t) - a.shape[1] - 1)
                / (m @ m)
            ),
        ]
    )


def free_mass(m, m2, m1=0.6):
    # No timing amplitude or periastron angle. Fix physical reflex axis;
    # fit inclination, node and periastron argument, profiling all plate terms.
    from scipy.optimize import least_squares

    axis = (m.orbit[0] / YEAR) ** (2 / 3) * m2 / (m1 + m2) ** (2 / 3)

    def coeff(i, n, delta):
        c = np.cos(i)
        s, q = np.sin(n), np.cos(n)
        a, b = np.cos(delta), np.sin(delta)
        return np.stack(
            [
                np.ones_like(c),
                *(
                    axis / m.orbit[4] * z
                    for z in (
                        a * s + b * c * q,
                        a * q - b * c * s,
                        -b * s + a * c * q,
                        -b * q - a * c * s,
                    )
                ),
            ],
            axis=-1,
        )

    def residual(p):
        v = m.ortho[:, 1:] @ coeff(*p)
        return m.ortho[:, 0] - v * (m.ortho[:, 0] @ v) / (v @ v)

    grid = np.mgrid[0 : np.pi : 13j, 0 : np.pi * 2 : 25j, 0 : np.pi : 13j].reshape(
        3, -1
    )
    z = coeff(*grid)
    g = m.gram
    score = g[0, 0] - (z @ g[0, 1:]) ** 2 / np.sum((z @ g[1:, 1:]) * z, axis=1)
    costs = []
    for i in np.argsort(score)[:10]:
        r = least_squares(residual, grid[:, i], max_nfev=500)
        assert r.success
        costs.append(
            [
                r.fun @ r.fun,
                np.degrees(np.arccos(np.cos(r.x[0]))),
                (np.degrees(r.x[2]) + m.orbit[3]) % 180,
                axis * abs(np.sin(r.x[0])),
            ]
        )
    return np.array(min(costs))


def outcome(m, primary=0.6):
    f = m.fit()
    return np.r_[
        m.describe(f, primary),
        *[fit_at(m, v, primary)[0] - f[0] for v in (0.55, 1.0, 1.2, 1.4, 1.98)],
    ]


def stress():
    d, u = read_inputs()
    rows = []

    def one(name, x=d, y=u, orb=L2, primary=0.6, **kw):
        m = Orbit(x, y, orb, **kw)
        rows.append([name, len(x), len(y), *outcome(m, primary)])

    one("nominal")
    one("L1", orb=L1)
    for m1 in [0.5, 0.7]:
        one("primary " + str(m1), primary=m1)
    for mode in ["agis_al", "all_al"]:
        one(mode, x=read_inputs(mode)[0])
    for floor in [0.1, 0.15, 0.35, 0.5]:
        one("floor " + str(floor), floor=floor)
    one("loose frame", frame=(3.0, 1.0), hipscale=2.0)
    one("very loose frame", frame=(5.0, 2.0), hipscale=2.0)
    one(
        "perspective",
        persp=-(phi(u) @ [-70, -53])
        * 95
        / 670
        * 1.02271e-6
        * ((u.mjd.values - REF) / YEAR) ** 2,
    )
    one("gate", nuisance=pd.get_dummies(d.gate, drop_first=True, dtype=float))
    one(
        "brightness",
        nuisance=np.c_[d.relative, phi(d) * (1 / d.relative.values - 1)[:, None]],
    )
    col = d[d.bprp.notna()]
    one(
        "color",
        x=col,
        nuisance=np.c_[col.bprp, col.color, col.color * (col.bprp - col.bprp.mean())],
    )
    one("calibrator", nuisance=d.color)
    one(
        "pulsation",
        nuisance=np.c_[
            np.cos(2 * np.pi * phase(d.mjd.values)),
            np.sin(2 * np.pi * phase(d.mjd.values)),
        ],
    )
    one(
        "direction",
        nuisance=np.c_[
            np.sign(np.sin(np.deg2rad(d.angle))), np.sign(np.cos(np.deg2rad(d.angle)))
        ],
    )
    for name, mask in [
        ("east", phi(d)[:, 0] > 0),
        ("gate 9+", d.gate >= 9),
        ("bright", d.relative > 1),
    ]:
        for sign in [True, False]:
            one(name + str(sign), x=d[mask == sign])
    return pd.DataFrame(
        rows,
        columns=[
            "test",
            "n",
            "hip",
            "line",
            "cost",
            "i",
            "node",
            "pi",
            "m",
            "axis",
            "rms",
            "d55",
            "d1",
            "d12",
            "d14",
            "d198",
        ],
    )


def light_test(d, u, m2, l, variable=True, m1=0.6):
    # l is the fraction of mean total G supplied by a constant secondary.
    # Use mean fraction at Hipparcos, with a separate variability stress below.
    a = 1 / d.relative.values if variable else np.ones(len(d))
    light = 1 - l * (1 + m1 / m2) * np.r_[a, np.ones(len(u) + 4)]
    assert np.all(light[: len(d)] < 1.000001)
    m = Orbit(d, u, light=light[:, None])
    fit = fit_at(m, m2, m1)
    return fit[0], np.rad2deg(fit[1]), fit[3][4]


def blend_profile(d, u, m2, variable=True):
    from scipy.optimize import minimize_scalar

    def f(l):
        return light_test(d, u, m2, l, variable)[0]

    limit = min(d.relative.min() - 0.001, m2 / (m2 + 0.6))
    grid = np.linspace(0, limit, 17)
    scores = [f(x) for x in grid]
    ix = np.argmin(scores)
    r = minimize_scalar(
        f,
        bounds=(grid[max(0, ix - 1)], grid[min(ix + 1, len(grid) - 1)]),
        method="bounded",
    )
    assert r.success
    best = min([(r.fun, r.x), (scores[ix], grid[ix])])
    return np.r_[best[1], *light_test(d, u, m2, best[1], variable)]


def blocks_test(d, u):
    res = []
    # Respect time groups. Hipparcos is shorter, sparser and noisier.
    for which in ["Gaia", "Hipparcos", "campaign"]:
        allblocks = (
            blocks(d)
            if which == "Gaia"
            else (blocks(u) if which == "Hipparcos" else runs(d))
        )
        estimates = []
        for sub in allblocks:
            m = Orbit(d, sub) if which == "Hipparcos" else Orbit(sub, u)
            estimates.append(outcome(m))
        x = np.stack(estimates)
        res.append(
            [
                which,
                len(x),
                *np.sqrt(np.diag(jk(x)))[[2, 3, 4, 5]],
                x[:, 5].min(),
                x[:, 5].max(),
                x[:, -2].min(),
                x[:, -1].min(),
            ]
        )
    return pd.DataFrame(
        res, columns="block groups i node pi mass min_m max_m mind14 mind198".split()
    )


def runs(d):
    k = np.cumsum(np.r_[True, np.diff(d.mjd.values) > 1])
    return [d[k != j] for j in np.unique(k)]


def corners(d, u):
    from itertools import product

    # Full two-sided corners of the timing error box, plus the central value
    # per coordinate. No probability assigned to this grid.
    errors = np.array(
        [[-29, -0.025, -40, -2, -0.09], [0, 0, 0, 0, 0], [29, 0.025, 45, 2, 0.11]]
    )
    rows = []
    for c in product(range(3), repeat=5):
        orb = L2 + errors[c, np.arange(5)]
        m = Orbit(d, u, orb)
        f = m.fit()
        for m1 in [0.5, 0.6, 0.7]:
            mass = m.describe(f, m1)[5]
            rows.append(
                [
                    *orb,
                    m1,
                    np.degrees(f[1]),
                    mass,
                    f[0],
                    fit_at(m, 1.4, m1)[0] - f[0],
                    fit_at(m, 1.98, m1)[0] - f[0],
                ]
            )
    return pd.DataFrame(rows, columns="period e T w proj m1 i m cost d14 d198".split())


def vector_check(mass=1.98, orb=L2):
    # Kervella et al. 2019 Table 3 and eq. 7. Use the paper's parallax.
    from motion import apparent

    plx = 1.592
    pm = np.array([[0.20, 3.01], [0.75, 0.30]])
    vel = np.column_stack([pm * 4.74047 / plx, [0.33, 0.83]])
    normal = np.cross(vel[0], vel[1])
    tilt = np.degrees(np.arccos(normal[2] / np.linalg.norm(normal)))

    def between(x):
        return np.degrees(
            np.arccos(x[0] @ x[1] / np.linalg.norm(x[0]) / np.linalg.norm(x[1]))
        )

    t = 51544.5 + (np.array([1991.25, 2015.5]) - 2000) * YEAR
    x, y = xy(t, orb[0], orb[1], 2 * np.pi * (REF - orb[2]) / orb[0]).T
    true = np.arctan2(y, x)
    # In the orbital plane the velocity is proportional to (-sin v, e+cos v).
    angle = between(np.c_[-np.sin(true), orb[1] + np.cos(true)])

    def sky_at(years):
        return plx * apparent(
            51544.5 + (years - 2000) * YEAR, orb, np.arcsin(sini(mass, 0.6, orb)), 0.0
        )

    years = np.arange(2014.57, 2016.4, 0.02)
    mu = (
        np.polyfit(years - 2015.5, sky_at(years), 1)[0]
        - np.diff(sky_at(np.array([1991.25, 2015.5])), axis=0)[0] / 24.25
    )
    return np.array(
        [tilt, between(vel), angle, np.linalg.norm(pm[1]), np.linalg.norm(mu)]
    )


def barnes(floor=2.0, drop=False):
    # Barnes et al. 2021, Table 5. One systemic estimate per literature source.
    t = np.array(
        [
            2426076,
            2436821,
            2438039,
            2443993,
            2446894,
            2446985,
            2447975,
            2449473,
            2449487,
            2454922,
            2456782,
        ]
    )
    v = np.array(
        [104.0, 92.0, 88.01, 90.0, 77.0, 84.2, 75.0, 101.0, 96.0, 102.95, 94.15]
    )
    err = np.array([28.0, 1.0, 0.76, 2.0, 2.0, 7.34, 17.0, 3.0, 3.0, 2.4, 0.17])
    w = 1.0 / (err**2 + floor**2)
    if drop:
        w[t == 2446894] = 0
    pred = radial(t - 2400000.5)

    def loss(q):
        return np.sum(w * (q - np.average(q, weights=w)) ** 2)

    return np.r_[loss(v), loss(v - pred), np.average(v - pred, weights=w)]


def cubic(d, u):
    # Project the fitted orbit through a cubic in the ACTUAL scanning geometry.
    from motion import parvector

    m = Orbit(d, u)
    _, i, node, b, _ = m.fit()
    t = ((d.mjd.values - (51544.5 + 17.5 * YEAR)) / YEAR)[:, None]
    a = phi(d)
    x = np.c_[plate(d), a * t**2 / 2, a * t**3 / 6, d.color]
    w = noise(d, 0.1)
    sim = b[4] * parvector(d, L2, i, node)

    def coeff(y):
        return np.linalg.lstsq(x / w[:, None], y / w, rcond=None)[0][5:9]

    return np.stack([coeff(d.al.values), coeff(sim)])
