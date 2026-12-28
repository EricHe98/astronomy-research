"""Kepler geometry from WIYN waveform. Keep the fitted RV amplitude out of the sky fits."""

import numpy as np
from scipy.optimize import least_squares

TWOPI = 2 * np.pi
REF = 57500.0


def kepler(t, z):
    # P, mean longitude at REF, e cos(omega), e sin(omega).
    p, l, h, k = np.moveaxis(np.asarray(z)[..., :4], -1, 0)[..., None]
    e = np.hypot(h, k)
    w = np.arctan2(k, h)
    M = TWOPI * (t - REF) / p + l - w
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(9):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return e, w, E


def velocity(t, z):
    e, w, E = kepler(t, z)
    return ((np.cos(E) - e) * np.cos(w) - np.sqrt(1 - e**2) * np.sin(E) * np.sin(w)) / (
        1 - e * np.cos(E)
    ) + e * np.cos(w)


def ellipse(t, z):
    e, w, E = kepler(t, z)
    X = np.cos(E) - e
    Y = np.sqrt(1 - e**2) * np.sin(E)
    return X * np.cos(w) - Y * np.sin(w), X * np.sin(w) + Y * np.cos(w)


def seed(shape):
    p, e, angle, tp = shape
    w = np.deg2rad(angle)
    return np.array([p, ((REF - tp) * TWOPI / p + w) % TWOPI, e * np.cos(w), e * np.sin(w)])


def spec(row):
    t, y = np.array(row["vel"]).T
    q = seed(row["shape"])
    vel = velocity(t, q)
    scale = max(row["precision"], 0.4)
    gamma, amp = np.linalg.lstsq(np.column_stack([np.ones_like(t), vel]), y, rcond=None)[0]

    def resid(x):
        z = x.copy()
        e = np.hypot(z[2], z[3])
        if e >= 0.93:
            z[2:4] *= 0.93 / e
        return np.r_[(z[4] + z[5] * velocity(t, z) - y) / scale, max(e - 0.93, 0) * 1000]

    # Local refinement of the known ephemeris. The period box is tighter for
    # the 11-hour orbit to avoid cycle jumps.
    lim = min(0.16 * q[0], 0.38 * q[0] ** 2 / np.ptp(t))
    l = least_squares(
        resid,
        [*q, gamma, max(amp, 1)],
        loss="soft_l1",
        f_scale=2.0,
        x_scale="jac",
        bounds=(
            [q[0] - lim, q[1] - 2.0, -0.94, -0.94, -300, 0],
            [q[0] + lim, q[1] + 2.0, 0.94, 0.94, 300, 200],
        ),
    )
    assert l.success
    a = l.x
    R = resid(a)[:-1]
    J = l.jac[:-1]
    H = np.linalg.pinv(J.T @ J)
    # Season-clustered RV covariance in addition to reported measurement noise.
    groups = np.floor((t - 53000) / 365.25)
    G = len(set(groups))
    S = np.stack([J[groups == g].T @ R[groups == g] for g in set(groups)])
    block = H @ (S.T @ S) @ H * G / (G - 1)
    # Keep the larger variance along each whitened direction.
    base = H * max(1.0, R @ R / (len(t) - 6))
    return a, envelope(base, block), R


def envelope(base, alt):
    L = np.linalg.cholesky(base)
    X = np.linalg.inv(L)
    w, v = np.linalg.eigh(X @ alt @ X.T)
    return L @ (v * np.maximum(1.0, w)) @ v.T @ L.T


def rv_samples(row, n, rng):
    z, C, _ = spec(row)
    draws = z + rng.normal(size=(n * 12, 6)) @ np.linalg.cholesky(C).T
    ok = (draws[:, 0] > 0) & (np.hypot(draws[:, 2], draws[:, 3]) < 0.94) & (draws[:, 5] > 0)
    assert ok.sum() >= n
    return np.vstack([z, draws[ok][:n]])
