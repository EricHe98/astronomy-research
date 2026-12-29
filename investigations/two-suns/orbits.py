"""Published Kepler-34 and Kepler-35 Jacobi elements. Times are BJD TDB - 2450000."""

from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq

DAY = 86400.0
G = 2.959122e-4
JUP = 0.000954638
RS = 0.00465116
C = 173.14463267424


@dataclass(frozen=True)
class System:
    n: int
    m: tuple
    r: tuple
    limb: tuple
    start: float
    binary: tuple
    outer: tuple
    mj: float
    initial: tuple
    periods: tuple


# (period, e sin w, e cos w, mean longitude, inclination, node)
# The early separate period fits locate windows only. A common period
# defines the linear ephemeris from which the two sets of times depart.
STAR = {
    34: System(
        34,
        (1.0479, 1.0208),
        (1.1618, 1.0927),
        ((0.435, 0.092), (0.360, 0.248)),
        4969.2,
        (27.7958103, 0.49377, 0.165828, 300.197, 89.8584, 0),
        (288.822, 0.025, 0.180, 106.5, 90.355, -1.74),
        0.220,
        (4979.72308, 4969.17926),
        (27.7958070, 27.7957502),
    ),
    35: System(
        35,
        (0.8877, 0.8094),
        (1.0284, 0.7861),
        ((0.306, 0.310), (0.074, 0.901)),
        4965.85,
        (20.733666, 0.1418, 0.0086413, 89.1784, 90.4238, 0),
        (131.458, 0.035, 0.017, 136.4, 90.76, -1.24),
        0.127,
        (4965.84580, 4976.32812),
        (20.7337496, 20.7337277),
    ),
}


def state(elements, m, t):
    p, es, ec, l, i, node = elements
    a = (G * m * (p / (2 * np.pi)) ** 2) ** (1 / 3)
    e = np.hypot(es, ec)
    w = np.arctan2(es, ec)
    m0 = np.deg2rad(l) - w + 2 * np.pi * np.asarray(t) / p
    E = m0
    for _ in range(8):
        E = E - (E - e * np.sin(E) - m0) / (1 - e * np.cos(E))
    x = a * (np.cos(E) - e)
    y = a * np.sqrt(1 - e * e) * np.sin(E)
    omega = 2 * np.pi / p / (1 - e * np.cos(E))
    vx = -a * np.sin(E) * omega
    vy = a * np.sqrt(1 - e * e) * np.cos(E) * omega
    i, node = np.deg2rad([i, node])

    def turn(x, y):
        u = x * np.cos(w) - y * np.sin(w)
        v = x * np.sin(w) + y * np.cos(w)
        return (
            u * np.cos(node) - v * np.cos(i) * np.sin(node),
            u * np.sin(node) + v * np.cos(i) * np.cos(node),
            v * np.sin(i),
        )

    return np.array((*turn(x, y), *turn(vx, vy)))


def ref(n, kind, cycle):
    a = STAR[n]
    return a.initial[kind] + cycle * np.mean(a.periods)


def geometry(n, kind):
    a = STAR[n]

    def at(t):
        return state(a.binary, sum(a.m), t - a.start)

    def f(t):
        x, y, z, u, v, _ = at(t)
        return x * u + y * v

    t = a.initial[kind]
    zero = brentq(f, t - 0.1, t + 0.1)
    assert (at(zero)[2] > 0) == (kind == 0)

    def edge(t):
        x, y = at(t + zero)[:2]
        return np.hypot(x, y) - sum(a.r) * RS

    left, right = brentq(edge, -0.9, 0), brentq(edge, 0, 0.9)
    return zero, (right - left) * 0.5


"""Relative motion of the binary and planet in Jacobi coordinates."""
from scipy.integrate import solve_ivp


def predictions(n, mult=1.0, relativity=True, rtol=2.0e-13, outer=None, end=10600.0):
    """Apparent stellar conjunctions. Index by eclipse type and binary cycle."""
    s = STAR[n]
    m = sum(s.m)
    planet = mult * s.mj * JUP
    initial = np.r_[
        state(s.binary, m, 0.0),
        state(s.outer if outer is None else outer, m + planet, 0.0),
    ]
    fa = s.m[0] / m
    fb = s.m[1] / m
    eta = fa * fb
    GM = G * m
    gp = G * planet
    GT = GM + gp

    def acceleration(t, y):
        x, b, z, u, v, w, X, Y, Z, U, V, W = y
        rr = x * x + b * b + z * z
        r = rr**0.5
        grav = GM / (rr * r)
        # Vectors from A, B to the planet.
        ax, ay, az = X + fb * x, Y + fb * b, Z + fb * z
        bx, by, bz = X - fa * x, Y - fa * b, Z - fa * z
        p = (ax * ax + ay * ay + az * az) ** (-1.5)
        q = (bx * bx + by * by + bz * bz) ** (-1.5)
        if relativity:
            rv = x * u + b * v + z * w
            d = (
                (4 + 2 * eta) * GM / r
                - (1 + 3 * eta) * (u * u + v * v + w * w)
                + 1.5 * eta * rv * rv / rr
            )
            k = grav * (d / (C * C) - 1.0)
            h = grav * (4.0 - 2 * eta) * rv / (C * C)
        else:
            k, h = -grav, 0.0
        return (
            u,
            v,
            w,
            k * x + h * u + gp * (q * bx - p * ax),
            k * b + h * v + gp * (q * by - p * ay),
            k * z + h * w + gp * (q * bz - p * az),
            U,
            V,
            W,
            -GT * (fa * p * ax + fb * q * bx),
            -GT * (fa * p * ay + fb * q * by),
            -GT * (fa * p * az + fb * q * bz),
        )

    # The discovery analysis preceded the UTC to TDB correction in DR19.
    epoch = s.start + 66.184 / DAY
    result = []
    for stop in (-1.0, end - epoch + 2):
        sol = solve_ivp(
            acceleration,
            (0.0, stop),
            initial,
            method="DOP853",
            dense_output=True,
            rtol=rtol,
            atol=rtol * 0.002,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        result.append(sol.sol)

    def apparent(t):
        a = result[int(t >= 0)](t)
        r, v, R, V = a[:3], a[3:6], a[6:9], a[9:]
        # z points toward us. At fixed arrival time the nearer star emits later.
        # Evaluate the apparent separation through first order in v/c.
        d = -(gp / GT) * R[2] + (fa - fb) * r[2]
        acc = np.array(acceleration(t, a)[3:6])
        dv = -(gp / GT) * V[2] + (fa - fb) * v[2]
        return (
            r + (d * v - gp / GT * r[2] * V) / C,
            v + (dv * v + d * acc - gp / GT * v[2] * V) / C,
        )

    def derivative(t):
        r, v = apparent(t)
        return r[0] * v[0] + r[1] * v[1]

    out = np.empty((2, int((end - min(s.initial)) / np.mean(s.periods)) + 1))
    for k, c in np.ndindex(out.shape):
        near = ref(n, k, c) - epoch
        mid = brentq(derivative, near - 0.22, near + 0.22, xtol=1.0e-10)
        assert (apparent(mid)[0][2] > 0) == (k == 0)
        out[k, c] = (mid - near) * DAY
    return out
