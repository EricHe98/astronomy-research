"""Point-mass check. Only the turn rate, not absolute phase, is compared."""

import numpy as np
from scipy.integrate import solve_ivp


def three(m=(1.44, 0.984, 0.944), angle=0, duration=30, step=20, e=0.2652):
    M, a, b = m
    m1 = a + b
    total = M + m1
    n = 2 * np.pi / 33.86
    w = 2 * np.pi / 1.6278
    # AU, solar masses and days. Jacobi vectors B_b−B_a, pair CM−A.
    G = 0.01720209895**2
    ai = (G * m1 / w**2) ** (1 / 3)
    ao = (G * total / n**2) ** (1 / 3)
    q = angle
    start = np.array(
        [
            ai * np.cos(q),
            ai * np.sin(q),
            ao * (1 - e),
            0,
            -ai * w * np.sin(q),
            ai * w * np.cos(q),
            0,
            ao * n * np.sqrt((1 + e) / (1 - e)),
        ]
    )

    def f(t, y):
        x, z, X, Z, u, v, U, V = y
        l = (x * x + z * z) ** -1.5
        xa, za, xb, zb = X - b / m1 * x, Z - b / m1 * z, X + a / m1 * x, Z + a / m1 * z
        la = (xa * xa + za * za) ** -1.5
        lb = (xb * xb + zb * zb) ** -1.5
        return [
            u,
            v,
            U,
            V,
            -G * (m1 * l * x + M * (xb * lb - xa * la)),
            -G * (m1 * l * z + M * (zb * lb - za * la)),
            -G * total / m1 * (a * xa * la + b * xb * lb),
            -G * total / m1 * (a * za * la + b * zb * lb),
        ]

    t = np.arange(duration * step) * 33.86 / step
    s = solve_ivp(
        f, (0, t[-1]), start, method="DOP853", rtol=3e-11, atol=1e-13, t_eval=t
    )
    assert s.success
    x, z, X, Z, u, v, U, V = s.y
    h = X * V - Z * U
    r = np.hypot(X, Z)
    ex = V * h / (G * total) - X / r
    ez = -U * h / (G * total) - Z / r
    rate = np.polyfit(t / 365.25, np.rad2deg(np.unwrap(np.arctan2(ez, ex))), 1)[0]
    simple = (
        360 * 365.25 / 33.86 * 0.75 * a * b / m1**2 * (ai / ao) ** 2 / (1 - e**2) ** 2
    )
    return simple, rate
