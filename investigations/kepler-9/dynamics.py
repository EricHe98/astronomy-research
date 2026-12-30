"""Jacobi orbital elements to astrocentric states. Units AU, day, solar mass."""

import numpy as np
from scipy.integrate import solve_ivp

G = 0.0002959122082855911
STAR = 1.034
EARTH = 1 / 332946.0487
MODES = np.loadtxt("modes.csv", delimiter=",", skiprows=1)[:, 1:-1]


def state(p, jac=True, sign=1, mass=EARTH):
    mb, pb, eb, ib, wb, Mb, mc, pc, ec, ic, n, wc, Mc = p
    m = np.array([STAR, mb * mass, mc * mass])

    def ellipse(period, e, i, node, w, M, mu):
        i, node, w, M = np.deg2rad([i, node, w, M])
        a = (mu * (period / (2 * np.pi)) ** 2) ** (1 / 3)
        E = M
        for _ in range(6):
            E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        c, s = np.cos(node), np.sin(node)
        P = np.array([c, s, 0])
        Q = np.array([-s * np.cos(i), c * np.cos(i), np.sin(i)])
        A = P * np.cos(w) + Q * np.sin(w)
        B = Q * np.cos(w) - P * np.sin(w)
        B *= np.sqrt(1 - e * e)
        pos = a * ((np.cos(E) - e) * A + np.sin(E) * B)
        vel = (
            (2 * np.pi / period)
            * a
            * (-np.sin(E) * A + np.cos(E) * B)
            / (1 - e * np.cos(E))
        )
        return np.r_[pos, vel]

    b = ellipse(pb, eb, ib, 0, wb, Mb, G * (m[0] + m[1]))
    c = ellipse(
        pc, ec, ic, sign * n, wc, Mc, G * (m[0] * (1 + m[2] / (m[0] + jac * m[1])))
    )
    if jac:
        c += b * m[1] / (m[0] + m[1])
    return m, np.array([b, c])


def deriv(t, s, m):
    a, b = s.reshape(2, 6)
    x, y = a[:3], b[:3]

    def force(r):
        return r / (r @ r) ** 1.5

    u, v, w = force(x), force(y), force(y - x)
    db = G * (-(m[0] + m[1]) * u + m[2] * (w - v))
    dc = G * (-(m[0] + m[2]) * v - m[1] * (w + u))
    return np.concatenate((a[3:], db, b[3:], dc))


def event(j):
    def node(t, s, m):
        a = s.reshape(2, 6)[j]
        return a[:2] @ a[3:5]

    node.direction = 1
    return node


def trajectory(p, span=1510, **kw):
    m, s = state(p, **kw)
    start = solve_ivp(
        deriv,
        [0, -0.75],
        s.ravel(),
        args=(m,),
        method="DOP853",
        rtol=3.0e-12,
        atol=3.0e-14,
    )
    res = solve_ivp(
        deriv,
        [-0.75, span],
        start.y[:, -1],
        args=(m,),
        method="DOP853",
        events=[event(0), event(1)],
        rtol=3.0e-12,
        atol=3.0e-14,
    )
    assert res.success and start.success
    for j in range(2):
        a = res.y_events[j].reshape(-1, 2, 6)[:, j]
        ok = a[:, 2] > 0
        yield np.column_stack(
            [
                res.t_events[j][ok],
                np.linalg.norm(a[ok, :2], axis=1),
                np.linalg.norm(a[ok, 3:5], axis=1),
            ]
        )
