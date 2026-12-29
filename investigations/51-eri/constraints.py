"""Retrospective minimum cost of a specified orbit size at fixed timing."""

import numpy as np
from scipy.optimize import minimize

from imaging import imaging
from search import alpha, design, partial, plate, size, weights


def problem(
    a, y, p, e=0.0, phase=0.0, joint=False, floor=0.1, method="linear", extra=None
):
    err = weights(a, floor)
    x = plate(a) if extra is None else np.c_[plate(a), extra]
    q = np.linalg.qr(x / err[:, None])[0]
    v = partial(y / err, q)
    z = partial(design(a, p, e, phase) / err[:, None], q)
    if joint:
        y2, z2 = imaging(p, e, phase, method=method)
        v = np.r_[v, y2]
        z = np.vstack([z, z2])
    cov = np.linalg.inv(z.T @ z)
    coef = cov @ (z.T @ v)
    gain = coef @ (z.T @ v)
    return v @ v, gain, coef, cov


def direction(a, b):
    return np.stack(
        [
            np.cos(a) * np.cos(b),
            np.cos(a) * np.sin(b),
            np.sin(a) * np.cos(b),
            np.sin(a) * np.sin(b),
        ],
        axis=-1,
    )


def boundary(beta, cov, target):
    """Distance squared to the nearest projected orbit with axis >= target.
    The largest singular value is the max of u.T @ matrix @ v over unit vectors.
    A union of half-spaces thus gives the exterior of the spectral norm ball.
    """
    if size(beta) >= target:
        return 0.0

    def objective(th):
        d = direction(*th)
        return (target - d @ beta) ** 2 / np.sum((d @ cov) * d, axis=-1)

    grid = np.indices((24, 48)).reshape(2, -1) * np.pi / 24
    k = objective(grid).argmin()
    res = minimize(objective, grid[:, k], method="BFGS", tol=1.0e-7)
    assert res.fun <= objective(grid[:, k]) + 1.0e-6
    return res.fun


def score(a, y, p, m, e=0.0, phase=0.0, **opts):
    null, gain, b, cov = problem(a, y, p, e, phase, **opts)
    d = boundary(b, cov, alpha(p, m))
    return np.array([null, gain, size(b), d, d - gain])


def multi(
    a,
    y,
    rv,
    period,
    ecc=0.0,
    floor=0.10,
    extra=None,
    rvfloor=0.43,
    method="linear",
    imgfloor=0.0,
    mass=20.0,
    plane_grid=False,
):
    """Profile a dark body of given mass at fixed P and e, all orientations.
    Nuisance coefficients are fitted again at every trial orbit. Scores
    are *changes* from the model without this object.
    """
    from search import PLX, orient, shape
    from waves import F, terms

    g = rv[rv[:, 3] == 0]
    t = g[:, 0]
    w = 1 / np.hypot(g[:, 2], rvfloor)
    q = np.linalg.qr(np.c_[np.ones(len(t)), terms(t), terms(t, 2 * F)] * w[:, None])[0]
    vel = partial(w * g[:, 1], q)
    # Cache projected quadratic forms to optimize orientation at each
    # of 24 periastron times for e>0. The angular variables below describe
    # the same star in Gaia AL, radial velocity and relative imaging.
    scale = alpha(period, mass)
    params = []
    for ph in np.arange(24 if ecc else 1) / 24:
        _, _gain, b, cov = problem(a, y, period, ecc, ph, floor=floor, extra=extra)
        ig = np.linalg.inv(cov)
        ep = shape(t + 5197.5, period, ecc, ph)
        cs = ep[:, 0] + ecc
        ss = ep[:, 1] / np.sqrt(1 - ecc**2)
        sp = 2 * np.pi / period / (1 - ecc * cs) * 149597870.7 / 86400 / PLX
        k = partial((sp * w)[:, None] * np.c_[-ss, cs * np.sqrt(1 - ecc**2)], q)
        im, ik = imaging(period, ecc, ph, method=method, floor=imgfloor)
        params.append(((ig, ig @ b), (k.T @ k, k.T @ vel), (ik.T @ ik, ik.T @ im)))

    def cost(ang, j):
        node, inc, omega = ang
        beta = scale * orient(node, np.cos(inc), omega)
        z = (
            scale
            * np.sin(inc)[..., None]
            * np.stack([np.sin(omega), np.cos(omega)], -1)
        )
        return np.stack(
            [
                np.sum(((v @ h) - 2 * d) * v, axis=-1)
                for v, (h, d) in zip([beta, z, beta], params[j], strict=True)
            ],
            -1,
        )

    if plane_grid:
        # Both senses and the visual node ambiguity of b. This is a grid
        # sensitivity, not an exclusion over continuously varying orbits.
        angles = np.meshgrid([37.1, 217.1], [152.6, 27.4], np.arange(0., 360., .5))
        angles = np.deg2rad(np.array(angles).reshape(3, -1))
        return min(cost(angles, j).sum(-1).min() for j in range(len(params)))

    # Cover both signs of line of sight and both senses of motion.
    rng = np.random.default_rng(519)
    angles = rng.uniform(0, 2 * np.pi, (3, 1536))
    angles[1] = np.arccos(rng.uniform(-1, 1, angles.shape[1]))
    scores = np.stack([cost(angles, j) for j in range(len(params))])
    result = []
    for instruments in [1, 2, 3]:
        values = scores[:, :, :instruments].sum(-1)
        sols = []
        for j in range(len(params)):

            def obj(v, j=j, i=instruments):
                return cost(v, j)[:i].sum()

            indices = np.argsort(values[j])
            for k in indices[: (2 if ecc else 10)]:
                res = minimize(obj, angles[:, k], method="BFGS", tol=1.0e-6)
                assert res.fun <= values[j, k] + 1.0e-5
                sols.append((res.fun, j, res.x))
        _, j, x = min(sols, key=lambda a: a[0])
        result.append(np.r_[cost(x, j), np.rad2deg(x) % 360, j / 24])
    return np.array(result)


def eccentric_example(a, y, rv, period, ecc, solution):
    """Rebuild a fitted three-dimensional path without the orbit optimizer's RV formula."""
    from imaging import TABLE, orbit_refit, slopes
    from search import CUT, PLX, shape
    from waves import F, terms

    node, inc, omega = np.deg2rad(solution[3:6])
    phase = solution[6]
    scale = alpha(period, 20)
    # Two perpendicular axes of the orbit, in north, east and receding directions.
    u = np.array([np.cos(node), np.sin(node), 0.])
    v = np.array([-np.sin(node)*np.cos(inc), np.cos(node)*np.cos(inc), np.sin(inc)])
    axes = scale * np.array([[np.cos(omega), np.sin(omega)],
                             [-np.sin(omega), np.cos(omega)]]) @ np.array([u, v])

    def path(t):
        return shape(t, period, ecc, phase) @ axes

    def change(signal, measured, err, nuisance):
        q = np.linalg.qr(nuisance / err[:, None])[0]
        shifted = partial((measured-signal) / err, q)
        null = partial(measured / err, q)
        return shifted @ shifted - null @ null

    pos = np.sum(path(a[:, 0])[:, :2] * a[:, 4:6], axis=1)
    sky = change(pos, y, weights(a, 0.10), plate(a))
    t, speed, uncertainty = rv[rv[:, 3] == 0, :3].T
    d = t + 5197.5
    h = .0005
    vz = (path(d+h) - path(d-h))[:, 2] * (149597870.7/PLX) / (2*h*86400)
    doppler = change(vz, speed, np.hypot(uncertainty, .43),
                     np.c_[np.ones(len(t)), terms(t), terms(t, 2*F)])
    np.testing.assert_allclose([sky, doppler], solution[:2], atol=1e-5)
    # Allow a fresh six-element visual orbit for b instead of local corrections.
    trial = np.r_[period, ecc, phase, axes[:, :2].ravel()]
    alt = orbit_refit(trial)[0] - orbit_refit(np.r_[trial[:3], np.zeros(4)])[0]
    # Independently check the short-minus-long proper-motion budget, without
    # treating it as another independent data set. Same approximation as baseline().
    fake = a.copy()
    fake[:, 7] = pos
    epochs = np.array([48225.7, 48156.6, 57300.6, 57337.3])
    hg = path(epochs-49999.5)[np.arange(4), [1, 0, 1, 0]]
    pm = slopes(fake) - (hg[2:]-hg[:2]) / ((epochs[2:]-epochs[:2])/365.25)
    # True anomaly ±90 degrees bounds the brief interval around periastron.
    half = period * (np.arccos(ecc) - ecc*np.sqrt(1-ecc**2)) / (2*np.pi)
    def nearest(x):
        return np.min(np.abs((x - CUT + (phase+.5)*period) % period - period/2))

    coverage = [nearest(x) for x in (a[:, 0], d, TABLE[:, 0]-49999.5)]
    amplitude = scale*np.sin(inc)*2*np.pi*149597870.7/(period*PLX*86400*np.sqrt(1-ecc**2))
    print("20 MJ at e, contributions, angles and phase", ecc, solution)
    print("linear and nonlinear imaging totals", solution[:3].sum(), sky+doppler+alt)
    print("RV K, half span, nearest (sky, velocity, images), proper motion",
          amplitude, half, coverage, pm)
    return np.r_[solution[:3].sum(), sky+doppler+alt, half, coverage, pm]
