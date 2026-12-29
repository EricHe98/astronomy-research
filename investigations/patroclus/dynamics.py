"""Local state variations about Gaia's heliocentric solution. Absolute positions never fix the mass split."""

import numpy as np
from scipy.integrate import solve_ivp

AU = 149597870.7
RAD = 206264806.247
LOW = 0.220231
EQUAL = 104**3 / (104**3 + 113**3)


def sky(ra, dec):
    a, b = np.deg2rad([ra, dec])
    east = np.array([-np.sin(a), np.cos(a), np.zeros_like(a)]).T
    north = np.array([-np.cos(a) * np.sin(b), -np.sin(a) * np.sin(b), np.cos(b)]).T
    return np.stack([east, north], axis=1)


def propagate(state, dt):
    """Solar two-body variational equations. Perturbers and GR are omitted only in the correction operator."""

    def fun(t, s):
        r = s[:3]
        mu = 0.01720209895**2 / np.linalg.norm(r) ** 3
        H = mu * (3 * np.outer(r, r) / (r @ r) - np.eye(3))
        dy = H @ s[6:24].reshape(3, 6)
        return np.r_[s[3:6], -mu * r, s[24:], dy.ravel()]

    init = np.r_[state, np.eye(6).ravel()]
    y = np.zeros((len(dt), len(init)))
    for side in [-1, 1]:
        ix = side * dt >= 0
        if not ix.any():
            continue
        sol = solve_ivp(
            fun,
            (0, side * (abs(dt[ix]).max() + 1)),
            init,
            method="DOP853",
            rtol=2e-11,
            atol=2e-13,
            dense_output=True,
        )
        assert sol.success
        y[ix] = sol.sol(dt[ix]).T
    return y[:, :3], y[:, 6:].reshape(-1, 6, 6)[:, :3]


def design(pos, epoch, ra, dec, t, g):
    r, _ = propagate(pos, t - epoch)
    dist = np.linalg.norm(r - g, axis=1)
    r, phi = propagate(pos, t - epoch - dist * 0.00577551833)
    dist = np.linalg.norm(r - g, axis=1)
    z = sky(ra, dec)
    dif = np.einsum("nij,nj->ni", z, r - g) / dist[:, None]
    assert np.max(abs(dif)) < 0.02
    D = (z @ phi) / dist[:, None, None]
    D[:, :, 3:] /= 365.25
    return D, dist


def vanish(D, y):
    return y - D @ np.linalg.lstsq(D, y, rcond=1.0e-9)[0]


def orcus(t, ra, dec, dist):
    # Brown et al. (2010) ecliptic elements, without optimizing the phase on Gaia.
    inc, node, e, phi = np.radians([90.2, 50, 23.439291111, 143.1])
    m = phi + 2 * np.pi * (t - 2454439.780 - dist * 0.00577551833) / 9.5393
    c = np.cos(m)
    s = np.sin(m)
    x = c * np.cos(node) - s * np.sin(node) * np.cos(inc)
    y = c * np.sin(node) + s * np.cos(node) * np.cos(inc)
    z = s * np.sin(inc)
    r = np.array([x, y * np.cos(e) - z * np.sin(e), y * np.sin(e) + z * np.cos(e)]).T
    return np.einsum("nij,nj->ni", sky(ra, dec), r) * (8980 * RAD / AU / dist[:, None])


def grundy(jd, ra, dec, dist):
    """Grundy et al. 2018, circular solution in the J2000 equatorial frame. Return two quadratures."""
    inc, node, lon = np.radians([164.11, 269.3, 110.1])
    theta = lon - node + 2 * np.pi * (jd - 2457900.0 - dist * 0.00577551833) / 4.282680
    B = np.array(
        [
            [np.cos(node), -np.sin(node) * np.cos(inc)],
            [np.sin(node), np.cos(node) * np.cos(inc)],
            [0, np.sin(inc)],
        ]
    )
    c, s = np.cos(theta), np.sin(theta)
    rot = np.stack([np.c_[c, s], np.c_[-s, c]], axis=2)
    return sky(ra, dec) @ B @ rot * (688.5 * RAD / AU / dist[:, None, None])
