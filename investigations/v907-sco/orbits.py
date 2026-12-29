"""Velocity-only outer orbit, light-travel time and a dynamical eclipse forecast."""

import numpy as np
from eclipses import DAY, P, T
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

GM = 0.0002959122082855911  # AU^3 per solar mass per day^2
C = 299792.458
GSUN = 1.3271244e11
CHIRON = 0
GAIA = 1
NIGHT_SHIFT = 7  # cycles between the CHIRON pericenter and 2025


def anomalies(t, per, e, tp):
    m = 2 * np.pi * (np.asarray(t) - tp) / per
    E = m.copy()
    for _ in range(9):
        E = E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    return E, np.arctan2(np.sqrt(1 - e**2) * np.sin(E), np.cos(E) - e), m


def reflex(t, x):
    per, tp, e, w, K = x[:5]
    w = np.deg2rad(w)
    E, v, _ = anomalies(t, per, e, tp)
    rv = K * (np.cos(v + w) + e * np.cos(w))
    lt = (
        K
        * per
        * DAY
        * np.sqrt(1 - e**2)
        / (2 * np.pi * C)
        * ((np.cos(E) - e) * np.sin(w) + np.sqrt(1 - e**2) * np.sin(E) * np.cos(w))
    )
    return rv, lt


def centers(d, q=1.072):
    # Stored columns are time, instrument, lower-mass RV, error, higher-mass
    # RV, error, covariance, component-order known. Common units are days and km/s.
    t, ins, f, a, g, b, cov, known = d.T
    use = (known > 0) & np.isfinite(f + g + a + b)
    y = (f + q * g) / (1 + q)
    sy2 = (a * a + q * q * b * b + 2 * q * cov) / (1 + q) ** 2
    return t, ins, y, sy2, use


def fit(d, fix=None, inst=None, q=1.072, precession=0.0, gfloor=1.0, cfloor=0.4, initial=None):
    t, ins, y, sy2, use = centers(d, q)
    if inst is not None:
        use &= ins == inst
    extras = np.where(ins == GAIA, gfloor, cfloor)
    sig = np.sqrt(sy2 + extras**2)
    keys = [
        i
        for i in range(7)
        if not ((i == 0 and fix is not None) or (i >= 5 and inst is not None and i - 5 != inst))
    ]
    x = (
        np.array([143.88, 59792, 0.46, 200.0, 13.5, -17.3, -17.0])
        if initial is None
        else initial.copy()
    )
    if fix is not None:
        x[0] = fix
        if inst == GAIA:
            x[1] += (fix - 143.88) * 13

    def residual(z):
        xx = x.copy()
        xx[keys] = z
        per, tp, e, w, K, v1, v2 = xx
        gamma = np.where(ins == GAIA, v2, v1)
        rv, _ = reflex(t, [per, tp, e, w + precession * (t - 59760) / 365.25, K])
        return ((rv + gamma - y) / sig)[use]

    lo = np.array([135, 59740, 0.05, 100, 4, -35, -35])
    hi = np.array([151, 59830, 0.85, 300, 25, -2, -2])
    r = least_squares(
        residual, x[keys], bounds=(lo[keys], hi[keys]), x_scale="jac", ftol=1e-11, xtol=1e-12
    )
    assert r.success
    x[keys] = r.x
    return x, r.fun @ r.fun


def clocks(d):
    # Gaia DR4 t_periastron2 is measured relative to J2017.5. Select 2022 cycle.
    g = d["catalog"]
    ga = np.array([g[0], 57936.875 + g[1] + 13 * g[0], *g[2:5]])
    z = np.array([142.01, 59794.0, 0.467, 201.4, 13.75])
    t, i, y, s2, ok = centers(d["rv"])
    ok &= i == CHIRON

    # Zasche et al. do not tabulate the pericenter time. Recover the phase
    # with other printed elements fixed, floating the systemic velocity.
    def res(u):
        return (reflex(t[ok], [z[0], u[0], *z[2:]])[0] + u[1] - y[ok]) / np.sqrt(s2[ok] + 0.4**2)

    r = least_squares(res, [59793.0, -17.33])
    assert r.success
    z[1] = r.x[0]
    return {"Joint": fit(d["rv"])[0][:5], "Gaia": ga, "Zasche": z}


def geometry(i1=82.0, mut=26.2):
    # Conservation of angular momentum. Zasche Fig 6 invariable-plane
    # inclination and L_inner/L_outer. Choose the node for increasing i1.
    r = 0.47
    cs = np.sqrt(1 + r * r + 2 * r * np.cos(np.deg2rad(mut))) * np.cos(np.deg2rad(71)) - r * np.cos(
        np.deg2rad(i1)
    )
    i = np.arccos(cs)
    j = np.deg2rad(i1)
    delta = -np.arccos((np.cos(np.deg2rad(mut)) - np.cos(i) * np.cos(j)) / (np.sin(i) * np.sin(j)))
    h1 = np.array([0, -np.sin(j), np.cos(j)])
    px = np.array([np.cos(delta), np.sin(delta), 0])
    py = np.array([-np.sin(delta) * np.cos(i), np.cos(delta) * np.cos(i), np.sin(i)])
    h2 = np.cross(px, py)
    nodes = np.cross(h1, h2)
    return i, delta, np.arctan2(nodes @ py, nodes @ px)


def analytic(t, x, m3=1.062, mut=26.2, i1=82.0):
    # Rappaport et al. (2013), eqs. 8-10. Only periodic terms survive detrending.
    per, tp, e, w, K = x[:5]
    _, v, m = anomalies(t, per, e, tp)
    h = np.sin(np.deg2rad(mut)) ** 2
    phase = 2 * (np.deg2rad(w) - geometry(i1, mut)[2])
    amp = 3 / (8 * np.pi) * m3 / (5.3 + m3) * P**2 / per / (1 - e**2) ** 1.5 * DAY
    return amp * (
        (4 / 3 - 2 * h) * (np.arctan2(np.sin(v - m), np.cos(v - m)) + e * np.sin(v))
        + h * (np.sin(2 * v + phase) + e * np.sin(v + phase) + e / 3 * np.sin(3 * v + phase))
    )


def linear_residual(t, y, order=1):
    z = np.asarray(t)
    z = (z - z.mean()) / np.ptp(z)
    return y - np.polyval(np.polyfit(z, y, order), z)


def elements(total, period, e, omega, i, node, nu):
    a = (total * GM * (period / (2 * np.pi)) ** 2) ** (1 / 3)
    x = np.array([np.cos(node), np.sin(node), 0.0])
    y = np.array([-np.sin(node) * np.cos(i), np.cos(node) * np.cos(i), np.sin(i)])
    r = a * (1 - e * e) / (1 + e * np.cos(nu)) * (np.cos(omega + nu) * x + np.sin(omega + nu) * y)
    v = np.sqrt(total * GM / a / (1 - e * e)) * (
        -(np.sin(omega + nu) + e * np.sin(omega)) * x + (np.cos(omega + nu) + e * np.cos(omega)) * y
    )
    return np.r_[r, v]


def numerical(x, m3=1.062, mut=26.2, i1=82.0, e1=0.008, omega1=122.6, tol=2.0e-11,
              inner=(2.56, 2.74), trace=False, reverse_node=False):
    # Direct three-body integration in the barycentric frame, local to the
    # validation season. The RV elements are treated as osculating here.
    per, tp, e, w, K = x[:5]
    mass = np.array([*inner, m3])
    pair = sum(inner)
    i2, node, _ = geometry(i1, mut)
    if reverse_node:
        node = -node  # same mutual tilt, opposite sense of the inclination change
    first = round((60772 - T) / P)
    start = T + first * P
    wi = np.deg2rad(omega1)
    ab = elements(pair, P, e1, wi, np.deg2rad(i1), 0, np.pi / 2 - wi)
    AB = elements(pair + m3, per, e, np.deg2rad(w), i2, node, anomalies(start, per, e, tp)[1])
    cm = AB * m3 / (pair + m3)
    y = np.stack([cm + ab * mass[1] / pair, cm - ab * mass[0] / pair, cm - AB])

    def rhs(_, y):
        b = y.reshape(3, 6)
        r = b[:, :3]
        diff = r[None, :, :] - r[:, None, :]
        inv = (np.sum(diff * diff, axis=-1) + np.eye(3)) ** (-1.5)
        a = GM * np.sum(diff * (inv * mass)[:, :, None], axis=1)
        return np.column_stack([b[:, 3:], a]).ravel()

    def minimum(_, y):
        diff = y[:6] - y[6:12]
        return diff[0] * diff[3] + diff[1] * diff[4]

    minimum.direction = 1
    # Start a little before conjunction to capture every minimum incl. cycle 0.
    back = solve_ivp(rhs, (0, -0.18), y.ravel(), method="DOP853", atol=tol * 0.005, rtol=tol)
    sol = solve_ivp(
        rhs,
        (-0.18, 88),
        back.y[:, -1],
        events=minimum,
        dense_output=trace,
        method="DOP853",
        rtol=tol,
        atol=tol * 0.005,
        max_step=0.23,
    )
    assert sol.success and back.success
    times = sol.t_events[0] + start
    k = np.rint((times - T) * 2 / P).astype(int)
    assert np.all(np.diff(k) == 1) and k[0] == first * 2
    if trace:
        # Retrospective shape prediction at each minimum. z points away from us.
        dt = np.arange(-160, 160.01, 0.25)  # minutes
        sample = sol.t_events[0][:, None] + dt / DAY
        assert sample.min() > sol.t[0] and sample.max() < sol.t[-1]
        xyz = sol.sol(sample.ravel())[:9].reshape(9, *sample.shape)
        return k, dt, (xyz[:3] - xyz[6:]) * (149597870.7 / 695700)
    return k, (times - (T + k * P / 2)) * DAY


def forecast(x, **kw):
    k, y = numerical(x, **kw)
    t = T + k * P / 2
    r, l = reflex(t, x)
    a = analytic(t, x)
    out = np.zeros_like(y)
    for i in [0, 1]:
        m = k % 2 == i
        out[m] = linear_residual(t[m], y[m])
    return np.array([k, t, y, l, a, out]).T
