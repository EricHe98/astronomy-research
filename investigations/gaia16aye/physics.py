"""Interpretation conditional on the published light-curve family."""

from datetime import date

import numpy as np

from lens import PAPER, REF, binary, delta, earth, geometry, images
from motion import coords, plate, project, regress, rms, tracks
from study import ALL, SMOOTH, budget_branches, fit, matrix, test


def positions(t, p, theta):
    """Apparent foreground barycentre minus unlensed source, north and east."""
    u, r, m = geometry(t, delta(t), p)
    return -(u @ m.T) * theta, r @ m.T * theta


def summer(year):
    return (date(year, 8, 15) - date(2000, 1, 1)).days + 1544.5


def velocity(p, theta):
    """Lens minus source, Gould's geocentric to heliocentric transformation."""
    pi = np.linalg.norm(p[3:5])
    v = p[3:5] / pi * 365.25 / p[2] * theta
    return v, v + earth(REF)[1] * pi * theta * 365.25


def predictions(angle, error):
    t = np.array([summer(y) for y in [2021, 2026, 2027, 2028, 2030]])
    for p, theta in [(PAPER, 3.04), (SMOOTH, angle)]:
        pi = np.linalg.norm(p[3:5])
        v, w = velocity(p, theta)
        mass = theta / (8.144 * pi)
        print(
            "theta, piE, GR mass, primary, secondary, distance kpc, angular radius µas",
            np.round(
                [
                    theta,
                    pi,
                    mass,
                    mass / (1 + p[6]),
                    mass * p[6] / (1 + p[6]),
                    1 / (theta * pi + 1 / 15),
                    theta * 1.0e3 * 10 ** p[5],
                ],
                5,
            ),
        )
        print(
            "relative proper motion geo, hel, N, E",
            np.round([np.linalg.norm(v), np.linalg.norm(w), *w], 4),
        )
        pos, r = positions(t, p, theta)
        # Check independently with same-season finite differences, including
        # annual parallax, over exactly ten Julian years.
        j = positions(t + 3652.5, p, theta)[0]
        np.testing.assert_allclose((j - pos) / 10, np.tile(w, (len(t), 1)), atol=0.002)
        print("HJD, N, E, separation, PA, binary separation")
        print(
            np.c_[
                t,
                pos,
                np.linalg.norm(pos, axis=1),
                np.degrees(np.arctan2(pos[:, 1], pos[:, 0])) % 360,
                np.linalg.norm(r, axis=1),
            ].round(3)
        )
    rng = [
        np.linalg.norm(positions(t, p, theta)[0], axis=1)
        for p in [SMOOTH, PAPER, ALL]
        for theta in [angle - error, angle + error]
    ]
    print(
        "sensitivity envelope",
        np.min(rng, axis=0).round(2),
        np.max(rng, axis=0).round(2),
    )
    return pos


def stress(a, tr):
    """Post-lock counterfactuals. Keep the same variable-light weights."""
    t = a[:, 0]
    u, r, m = geometry(t, coords(a), SMOOTH)
    src = 1 - 0.22 / (0.22 + 0.78 * tr["A"])
    x = matrix(a, tr)
    fixed = []
    for rate in [-1, 0, 0.5, 0.8, 0.9, 0.95, 1, 1.05, 1.1, 1.2, 1.5, 2]:
        sep = binary(REF + rate * (t - REF), SMOOTH)[0]
        _amp, pos, n = images(u, sep, SMOOTH[6])
        k = np.sum((pos @ m.T) * a[:, 4:6], axis=1) * src
        z = test(a, x, k)
        fixed.append([rate, z["angle"], z["chi"], z["fixed"], sum(n == 5)])
    print(
        "binary speed factor, scale, cost, fixed cost, five images", np.round(fixed, 3)
    )
    # Extra lens/source orbital motion with arbitrary projected ellipse.
    # The foreground fraction times any projected combination of X and Y.
    ex = np.column_stack(
        [a[:, 4:6] * r[:, i, None] * (1 - src[:, None]) for i in (0, 1)]
    )
    res = test(a, np.c_[x[:, :-1], ex], tr["D"])
    print("Free lens orbit axes", res["angle"], res["gain"], res["chi"])
    # Alternative unrelated circular photocentre orbit. Give the null a search
    # over frequency and a free orientation, keeping its best zero-lensing fit.
    e = np.hypot(0.2, a[:, 8])
    y = a[:, 7]
    costs = []
    for freq in np.linspace(1 / 4000, 1 / 10, 1801):
        phase = 2 * np.pi * freq * (t - REF)
        X = np.c_[
            x, np.cos(phase[:, None]) * a[:, 4:6], np.sin(phase[:, None]) * a[:, 4:6]
        ]
        costs.append([regress(y, X, e)[0], 1 / freq])
    best = min(costs)
    print("circular binary rival chi and period", best)
    # Free the physical light-reweighting and luminous-orbit scales.
    X = np.c_[plate(a), tr["D"], tr["V"], tr["R"]]
    chi, v, _resid = regress(y, X, e)
    print(
        "separate D, V, orbit coefficients",
        v[-3:],
        np.sqrt(np.diag(np.linalg.inv((X.T / e**2) @ X)))[-3:],
        chi,
    )
    no_orbit = test(a, plate(a), tr["D"] + tr["V"])
    total = test(a, plate(a), tr["combined"])
    coef = regress(y, np.c_[plate(a), tr["combined"]], e)[1]
    print(
        "no orbital light, total, baseline parallax, source inference",
        no_orbit["chi"],
        total["chi"],
        coef[4],
        coef[4] - 0.22 * coef[5] * np.linalg.norm(SMOOTH[3:5]),
    )
    print("fixed rms", rms(project(y - 3.04 * tr["combined"], plate(a), e)))
    return np.array(fixed), best


def scale_budget(a, d, tr, field, primary, stats):
    # A deliberately wide sensitivity range. These terms are not independent
    # random variables. This is a working error scale, not a calibrated CI.
    noise = max(
        primary["se"],
        primary["se"] * np.sqrt(primary["chi"] / primary["dof"]),
        max(stats[:, 4]),
        field[:, 0, 0].std(ddof=1),
    )
    b = max(
        abs(fit(a, tracks(a, SMOOTH, f))["angle"] - primary["angle"])
        for f in [0.15, 0.30]
    )
    shifts = {
        k: max(abs(r["angle"] - primary["angle"]) for r in group.values())
        for k, group in budget_branches(a, d, tr).items()
    }
    extra = np.linalg.norm(list(shifts.values()))
    print("max angular changes (mas)", shifts)
    err = np.sqrt(noise**2 + b**2 + extra**2)
    print(
        "field/statistical, light sensitivity, extra and combined", noise, b, extra, err
    )
    return err


def physical_check(a, d, field, primary, stats):
    tr = tracks(a, SMOOTH)
    err = scale_budget(a, d, tr, field, primary, stats)
    sky = predictions(primary["angle"], err)
    speed, best = stress(a, tr)
    return err, sky, speed, best


def orbit_feedback(a, theta):
    """Retrospective scale sensitivity on one local, dimensionless branch."""
    from scipy.optimize import minimize_scalar
    from lens import scale

    # In the point-source path p[5] enters only through the angular
    # scale for GM. Hold the fitted dimensionless state vector fixed.
    def score(value):
        p = SMOOTH.copy()
        p[5] = np.log10(0.0092 / value)
        tr = tracks(a, p)
        result = test(a, matrix(a, tr), tr["D"], theta=value)
        return (
            binary(np.array([REF]), p)[1][2],
            result["angle"],
            result["chi"],
            result["fixed"],
            result["gain"],
        )

    base = scale(SMOOTH)[0]
    fit = minimize_scalar(
        lambda v: score(v)[3], bounds=(base - 0.2, base + 0.2), method="bounded"
    )
    assert fit.success
    report = np.array([[v, *score(v)] for v in (base, theta, fit.x)])
    print(
        "dynamic scale, period, fitted amplitude, free and tied cost, free gain",
        report.round(5),
    )
    p = SMOOTH.copy()
    p[5] = np.log10(0.0092 / fit.x)
    return report, imaged_separation(fit.x, p)


def imaged_separation(theta, p=SMOOTH, blend=0.22):
    """Foreground light and minor images relative to the major image."""
    t = np.array([summer(2027)])
    u, r, rot = geometry(t, delta(t), p)
    pos, mu = images(u, r, p[6], detail=True)
    major = mu[0].argmax()
    mu[0, major] = 0
    flux = blend / (1 - blend)
    out = []
    for share in [0, 0.15, 0.5]:
        orbit = (share - p[6] / (1 + p[6])) * r[0]
        centre = (flux * orbit + mu[0] @ pos[0]) / (flux + mu.sum())
        v = theta * (rot @ (centre - pos[0, major]))
        out.append([*v, np.linalg.norm(v), np.degrees(np.arctan2(v[1], v[0])) % 360])
    print("Aug 2027 light N E rho PA", np.round(out, 4))
    return np.asarray(out)
