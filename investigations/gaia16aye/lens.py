"""The binary prediction of Wyrzykowski et al., A&A 633 A98, Tables 5–6.

Sky order is north, east. HJD minus 2450000. Positions in units of theta_E.
"""

import erfa
import numpy as np

RA, DEC = np.deg2rad([295.004711, 30.131494])
DIR = np.array([np.cos(RA) * np.cos(DEC), np.sin(RA) * np.cos(DEC), np.sin(DEC)])
NE = np.array(
    [
        [-np.cos(RA) * np.sin(DEC), -np.sin(RA) * np.sin(DEC), np.cos(DEC)],
        [-np.sin(RA), np.cos(RA), 0],
    ]
)
REF = 7675.0
# t0 u0 tE piN piE log rho q s alpha sz gamma_xyz
PAPER = np.array(
    [
        7674.738,
        0.04,
        111.09,
        -0.373,
        -0.145,
        -2.519,
        0.639,
        1.007,
        5.339,
        0.404,
        0.384,
        0.591,
        -1.121,
    ]
)
ERR = np.array(
    [
        0.057,
        0.0014,
        0.41,
        0.002,
        0.001,
        0.003,
        0.004,
        0.002,
        0.002,
        0.028,
        0.009,
        0.012,
        0.032,
    ]
)


def earth(t):
    x = erfa.epv00(2450000.0, np.asarray(t))[0]
    return x["p"] @ NE.T, x["v"] @ NE.T


def delta(t, sat=None):
    pos, vel = earth(REF)
    xyz = earth(t)[0] if sat is None else sat
    return xyz - pos - (t[:, None] - REF) * vel


def scale(p=PAPER):
    pi = np.linalg.norm(p[3:5])
    theta = 0.0092 / 10 ** p[5]
    mass = theta / (8.144 * pi)
    dist = 1 / (theta * pi + 1 / 15)
    unit = theta * dist
    return theta, mass, dist, unit


def binary(t, p=PAPER):
    _, mass, _, unit = scale(p)
    gm = 4 * np.pi**2 * mass / unit**3
    r = np.array([p[7], 0, p[9]])
    v = p[7] * p[10:13]
    r0 = np.linalg.norm(r)
    a = 1 / (2 / r0 - v @ v / gm)
    assert a > 0
    ev = (v @ v / gm - 1 / r0) * r - (r @ v / gm) * v
    e = np.linalg.norm(ev)
    h = np.cross(r, v)
    x = ev / e
    y = np.cross(h / np.linalg.norm(h), x)
    beta = np.sqrt(1 - e**2)
    E0 = np.arctan2((r @ y) / beta, r @ x + a * e)
    n = (gm / a**3) ** 0.5
    M = E0 - e * np.sin(E0) + n * (t - REF) / 365.25
    E = M.copy()
    for _ in range(9):
        E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    r = a * ((np.cos(E) - e)[:, None] * x + (beta * np.sin(E))[:, None] * y)
    return r[:, :2], np.array(
        [a * unit, e, 2 * np.pi / n, np.degrees(np.arccos(h[2] / np.linalg.norm(h)))]
    )


def geometry(t, offset, p=PAPER):
    # x points from primary to secondary at the reference epoch.
    # Source relative to lens moves opposite the lens parallax vector.
    mu = np.array([np.cos(p[8]), -np.sin(p[8])])
    beta = np.array([-mu[1], mu[0]])
    par = p[3:5]
    amp = np.linalg.norm(par)
    proj = np.stack([-par / amp, np.array([par[1], -par[0]]) / amp], axis=1) @ np.stack(
        [mu, beta]
    )
    pos = (t[:, None] - p[0]) * mu / p[2] + p[1] * beta + amp * (offset @ proj)
    return pos, binary(t, p)[0], proj


def cmplx(z):
    return z[..., 0] + 1j * z[..., 1]


def images(src, r, q, detail=False):
    """Solve the complex lens equation and reject extraneous polynomial roots."""
    x = cmplx(src)
    s = cmplx(r)
    f = 1 / (1 + q)
    g = 1 - f
    a, b = -g * s, f * s
    # D=(z-a)(z-b), P=f(z-b)+g(z-a), bar(z)=bar(x)+P/D
    d = np.stack([a * b, -a - b, np.ones_like(x)], axis=1)
    p = np.stack([-f * b - g * a, np.ones_like(x), np.zeros_like(x)], axis=1)
    h1 = np.conj(x - a)[:, None] * d + p
    h2 = np.conj(x - b)[:, None] * d + p

    def product(u, v):
        out = np.zeros((len(x), 5), complex)
        for j in range(3):
            out[:, j : j + 3] += u[:, j, None] * v
        return out

    h = product(h1, h2)
    poly = np.zeros((len(x), 6), complex)
    poly[:, 1:] = h
    poly[:, :5] -= x[:, None] * h + product(d, f * h2 + g * h1)
    comp = np.zeros((len(x), 5, 5), complex)
    comp[:, np.arange(1, 5), np.arange(4)] = 1.0
    comp[:, 0, :] = -poly[:, 4::-1] / poly[:, 5:6]
    z = np.linalg.eigvals(comp)

    def evaluate(z):
        u = 1 / (z - a[:, None])
        v = 1 / (z - b[:, None])
        return z - np.conj(f * u + g * v) - x[:, None], np.conj(f * u**2 + g * v**2)

    residual, deriv = evaluate(z)
    # Polish the physical roots only, avoiding duplicate images.
    ok = abs(residual) < 1e-5
    for _ in range(2):
        z -= np.where(
            ok, (residual - deriv * np.conj(residual)) / (1 - abs(deriv) ** 2), 0.0
        )
        residual, deriv = evaluate(z)
    valid = ok & (abs(residual) < 1e-7)
    n = valid.sum(1)
    assert np.isin(n, [3, 5]).all(), np.unique(n, return_counts=True)
    weights = np.where(valid, 1 / abs(1 - abs(deriv) ** 2), 0.0)
    mag = weights.sum(1)
    centroid = (weights * z).sum(1) / mag
    if detail:
        return np.stack([z.real, z.imag], axis=2), weights
    return mag, np.c_[centroid.real, centroid.imag] - src, n


def predict(t, offset, p=PAPER):
    u, r, proj = geometry(t, offset, p)
    mag, d, n = images(u, r, p[6])
    return mag, d @ proj.T, n, u @ proj.T, r @ proj.T
