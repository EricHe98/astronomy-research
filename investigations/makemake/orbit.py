"""Observer-dependent relative astrometry of MK2. Distances km, angles mas or radians."""

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from pathlib import Path

AU = 149597870.7
MAS = 180 / np.pi * 3600000
T0 = 58178.0


def basis(ra, dec):
    a, d = np.deg2rad([ra, dec])
    u = np.stack([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)], axis=-1)
    e = np.stack([-np.sin(a), np.cos(a), 0 * a], axis=-1)
    return e, np.cross(u, e), u


east, north, los = basis(195.84, 24.61)


def geometry():
    rows = Path("geometry.csv").read_text().splitlines()[1:]
    return {w[0]: np.array(w[1:], float) for w in (z.split(",") for z in rows)}


def projection(g):
    e, n, u = basis(g[:, 2], g[:, 3])
    return np.stack([e, n], axis=1) * (MAS / (AU * g[:, 4]))[:, None, None]


def plane(o, c):
    ax = east * np.cos(o) + north * np.sin(o)
    ay = (-east * np.sin(o) + north * np.cos(o)) * c + los * np.sqrt(1 - c * c)
    return ax, ay


def orbit(v, t):
    a, p, phi, node, c = v[:5]
    l = 2 * np.pi * (t - T0) / p + phi
    ax, ay = plane(node, c)
    if len(v) == 7:
        h, k = v[5:]
        f = l.copy()
        for _ in range(6):
            f -= (f - h * np.sin(f) + k * np.cos(f) - l) / (
                1 - h * np.cos(f) - k * np.sin(f)
            )
        cf, sf = np.cos(f), np.sin(f)
        w = (h * sf - k * cf) / (1 + np.sqrt(1 - h * h - k * k))
        x, y = cf - h + k * w, sf - k - h * w
    else:
        x, y = np.cos(l), np.sin(l)
    return a * (x[..., None] * ax + y[..., None] * ay)


def prediction(v, g):
    return np.einsum("nij,nj->ni", projection(g), orbit(v, g[:, 1]))


def refine(v, g, xy, err=10.0, ecc=False):
    pg = projection(g)
    t = g[:, 1]

    def fun(x):
        return ((np.einsum("nij,nj->ni", pg, orbit(x, t)) - xy) / err).ravel()

    bound = np.array(
        [
            [9000, 8, -np.inf, -np.inf, -0.98, -0.35, -0.35],
            [75000, 60, np.inf, np.inf, 0.98, 0.35, 0.35],
        ]
    )
    k = 7 if ecc else 5
    start = np.r_[v, np.zeros(7 - len(v))][:k]
    fit = least_squares(
        fun, start, x_scale="jac", bounds=bound[:, :k], ftol=2e-10, xtol=2e-12
    )
    assert fit.success
    return (
        fit.x,
        float(fit.fun @ fit.fun),
        np.linalg.pinv(fit.jac.T @ fit.jac, rcond=1e-15),
    )


def starts(g, xy):
    # Generate cycle-count aliases with an unconstrained projected ellipse.
    t = g[:, 1] - T0
    uv = xy * (g[:, 4, None] * AU / MAS)
    freq = np.arange(1 / 50.0, 1 / 10.0, 1 / (40 * np.ptp(t)))
    phase = (2 * np.pi * freq[:, None]) * t
    mat = np.stack([np.cos(phase), np.sin(phase)], axis=2)
    m = np.linalg.pinv(mat) @ uv
    loss = np.sum((mat @ m - uv) ** 2, axis=(1, 2))
    jj = find_peaks(-loss)[0]
    for j in jj[np.argsort(loss[jj])[:30]]:
        u, s, vt = np.linalg.svd(m[j].T)
        if np.linalg.det(u) < 0:
            u[:, 1] *= -1
            s[1] *= -1
        if np.linalg.det(vt) < 0:
            vt[1] *= -1
            s[1] *= -1
        node = np.arctan2(*u[::-1, 0])
        phi = np.arctan2(*vt[::-1, 0])
        for more in [0, np.pi]:
            yield np.array(
                [
                    np.clip(s[0], 9500, 72000),
                    1 / freq[j],
                    phi + more,
                    node + more,
                    np.clip(s[1] / s[0], -0.95, 0.95),
                ]
            )


def search(g, xy, err=10.0, ecc=False):
    fits = []
    for u in starts(g, xy):
        v, c, cov = refine(u, g, xy, err)
        if ecc:
            v, c, cov = refine(v, g, xy, err, True)
        if all(
            (abs(v[1] - r[0][1]) > 0.0001 or np.cos(v[3] - r[0][3]) < 0.95)
            for r in fits
        ):
            fits.append((v, c, cov))
    return sorted(fits, key=lambda r: r[1])


def tilt(v, t):
    # Drift in the two orthogonal directions of pole space. Stress model,
    # not an attempt to measure a quadrupole. Phase advance is refitted.
    a, b = plane(v[3], v[4])
    u = orbit(v[:7], t)
    if len(v) == 7:
        return u
    pole = np.cross(a, b)
    direction = a * v[7] + b * v[8]
    w = np.linalg.norm(direction)
    if w == 0:
        return u
    # Rotation, without extra twist, taking pole toward direction.
    j = np.cross(pole, direction / w)
    theta = (t - T0) * w / 365.25
    return (
        u * np.cos(theta)[..., None]
        + np.cross(j, u) * np.sin(theta)[..., None]
        + np.outer(1 - np.cos(theta), j).reshape(u.shape)
        * np.sum(u * j, axis=-1)[..., None]
    )


def drift_fit(v, g, xy, rate=None):
    t = g[:, 1]
    pr = projection(g)

    def full(p):
        return p if rate is None else np.r_[p, rate]

    def fun(p):
        return ((np.einsum("nij,nj->ni", pr, tilt(full(p), t)) - xy) / 10.0).ravel()

    u = np.r_[v, np.zeros(2)] if rate is None else v
    f = least_squares(fun, u, x_scale="jac", xtol=1e-12)
    assert f.success
    return full(f.x), f.fun @ f.fun


def torque(v, g, xy):
    # Conservative J2 <= 0.03 and maximum |sin(obliquity) cos(obliquity)|=0.5.
    rate = (
        0.75
        * (2 * np.pi * 365.25 / v[1])
        * 0.03
        * (770 / v[0]) ** 2
        / (1 - v[5] ** 2 - v[6] ** 2) ** 2
    )
    return [
        drift_fit(v, g, xy, rate * np.array([np.sin(x), np.cos(x)]))
        for x in np.arange(12) * np.pi / 6
    ]
