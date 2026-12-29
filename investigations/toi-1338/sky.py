"""Four-body geometry in days, AU and solar masses. Epoch BTJD 1300."""

import numpy as np
from scipy.integrate import solve_ivp

# Wang & Liu (2024) Table 2. A mass, binary q,P,e,i,w,longitude,
# then P,i,longitude,node,sqrt(e) cos w,sqrt(e) sin w,m (last is m sin i).
jup = 1 / 1047.3486
g = 0.0002959122082855911
a0 = [
    1.1489,
    0.2753,
    14.6085738,
    0.155498,
    90.415,
    117.7692,
    270.1003,
    95.4223,
    90.494,
    104.39,
    -0.046,
    0.002,
    0.1488,
    0.0204,
    211.67,
    95.5,
    116.8,
    9.5,
    0.25,
    -0.236,
    0.2018,
]
a1 = [
    1.0936,
    0.28065,
    14.6085659,
    0.155489,
    90.403,
    117.7638,
    270.0958,
    95.4001,
    90.494,
    103.28,
    -0.076,
    0.0564,
    0.1729,
    0.0355,
    215.79,
    97,
    142.8,
    3.4,
    0.17,
    -0.046,
    0.234,
]
a2 = [
    1.1224,
    0.27783,
    14.608572,
    0.155633,
    90.426,
    117.7885,
    270.1157,
    95.3995,
    90.497,
    103.36,
    -0.052,
    0.051,
    0.17,
    0.0104,
    210.25,
    95.2,
    119.6,
    12.7,
    0.312,
    -0.052,
    0.221,
]


def init(a):
    mass = np.array([a[0], a[0] * a[1], a[13] * jup, a[20] * jup / np.sin(np.deg2rad(a[15]))])
    r = np.zeros((4, 6))
    for j in range(1, 4):
        if j == 1:
            p, e, i, w, lam = a[2:7]
            o = 0
        else:
            p, i, lam, o, cc, ss, _ = a[7 * j - 7 : 7 * j]
            e = cc**2 + ss**2
            w = np.rad2deg(np.arctan2(ss, cc))
        n = 2 * np.pi / p
        mu = g * sum(mass[: j + 1])
        rad = (mu / n**2) ** (1 / 3)
        M, w, i, o = np.deg2rad([lam - w - o, w, i, o])
        E = M
        for _ in range(8):
            E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        xx = np.array([np.cos(o), np.sin(o), 0])
        yy = np.array([-np.sin(o) * np.cos(i), np.cos(o) * np.cos(i), np.sin(i)])
        A = xx * np.cos(w) + yy * np.sin(w)
        B = (yy * np.cos(w) - xx * np.sin(w)) * np.sqrt(1 - e * e)
        r[j] = np.r_[
            rad * (A * (np.cos(E) - e) + B * np.sin(E)),
            n * rad / (1 - e * np.cos(E)) * (-A * np.sin(E) + B * np.cos(E)),
        ] + np.average(r[:j], weights=mass[:j], axis=0)
    return r - np.average(r, weights=mass, axis=0), mass


FAMILIES = np.array([a0, a1, a2])
NAMES = ["joint", "ESPRESSO", "HARPS"]
RADII = np.array([1.3334, 1.313, 1.3246]) * 0.00465047
SECTORS = np.array([3, 6, 10, 27, 30, 34, 37, 62, 65, 68, 89, 93, 96])
# Nearest half-days from a numerical search of Table 2, not published event times.
ANCHOR = np.array(
    [1391.5, 1484, 1579, 2050, 2142.5, 2238, 2331, 2989.5, 3085.5, 3178.5, 3744.5, 3837, 3932.5]
)


def acceleration(r, m):
    d = r[..., None, :, :] - r[..., :, None, :]
    return np.sum((g * m / (np.sum(d * d, axis=-1) + np.eye(4)) ** 1.5)[..., None] * d, axis=-2)


def motion(a, end=3936):
    r, m = init(a)

    def rhs(t, u):
        s = u.reshape(4, 6)
        return np.concatenate((s[:, 3:], acceleration(s[:, :3], m)), axis=1).ravel()

    sol = solve_ivp(
        rhs, [1300, end], r.ravel(), method="DOP853", rtol=2e-11, atol=2e-13, dense_output=True
    )
    assert sol.success
    return lambda t: sol.sol(np.atleast_1d(t)).T.reshape(-1, 4, 6)


def events(states, m, radius, body=2, light=True):
    # Evaluate a Taylor series near each conjunction. Iterate back to a
    # sub-second residual in the projected minimum, including light time.
    R = states[:, :, :3]
    V = states[:, :, 3:]
    A = acceleration(R, m)
    J = (acceleration(R + 0.0001 * V, m) - acceleration(R - 0.0001 * V, m)) / 0.0002
    dt = np.zeros(len(states))
    for _ in range(6):
        h = dt[:, None, None]
        if light:
            h = h + (R[:, :, 2:3] + h * (V[:, :, 2:3] + 0.5 * h * A[:, :, 2:3])) / 173.1446327
        p = R + h * (V + h * (0.5 * A + h * J / 6))
        v = V + h * (A + 0.5 * h * J)
        if light:
            v = v * (1 + v[:, :, 2:3] / 173.1446327)
        x, y, z = [s[:, body, :2] - s[:, 0, :2] for s in (p, v, A + h * J)]
        dy = (x * y).sum(1) / ((y * y + x * z).sum(1))
        dt -= dy
    assert abs(dy).max() < 1e-6 and (p[:, body, 2] > p[:, 0, 2]).all()
    impact = np.linalg.norm(x, axis=1) / radius
    speed = np.linalg.norm(y, axis=1) / radius
    curve = np.sum(z * y, axis=1) / (y * y).sum(1)
    return np.array([dt, impact, speed, curve]).T


def refine(fn, a, centers, radius, body=2, light=True):
    m = init(a)[1]
    centers = np.array(centers, dtype=float)
    for _ in range(3):
        ans = events(fn(centers), m, radius, body, light)
        centers += ans[:, 0]
    ans[:, 0] = centers
    return ans


if __name__ == "__main__":
    a = FAMILIES[1]
    fn = motion(a)
    print("Planet", refine(fn, a, ANCHOR, RADII[1]))
    # Primary eclipses and secondary occultations near the observing windows.
    for u in [1482.906, 2140.293, 3177.501, 3744.45 + 2.781]:
        print("Primary", refine(fn, a, [u], RADII[1], 1))
    t = np.arange(1484, 1496, 0.001)
    r = fn(t)
    d = r[:, 1, :2] - r[:, 0, :2]
    print("secondary", t[np.argmin(np.linalg.norm(d, axis=1))] - 1482.906)
