"""Keplerian projections and linearized heliocentric orbit corrections."""

import numpy as np
from scipy.optimize import least_squares

AU = 149597870.7
MAS = 206264806.24709636


def geometry(coords):
    a, b = np.deg2rad(coords[:, :2].T)
    east = np.column_stack((-np.sin(a), np.cos(a), np.zeros_like(a)))
    north = np.column_stack((-np.cos(a) * np.sin(b), -np.sin(a) * np.sin(b), np.cos(b)))
    return np.stack((east, north), axis=1)


def relative(jd, coords, orbit, phase=0):
    epoch, period, radius, e, ideg, node, arg, mean = orbit
    m = (
        np.deg2rad(mean + phase)
        + 2 * np.pi * (jd - epoch - coords[:, 2] * 499.004784 / 86400) / period
    )
    E = m
    for _ in range(8):
        E = m + e * np.sin(E)
    x = radius * (np.cos(E) - e)
    y = radius * np.sqrt(1 - e * e) * np.sin(E)
    inc, om, w, eps = np.deg2rad([ideg, node, arg, 23.439291111])
    r = x * np.cos(w) - y * np.sin(w)
    s = x * np.sin(w) + y * np.cos(w)
    X = r * np.cos(om) - s * np.sin(om) * np.cos(inc)
    Y = r * np.sin(om) + s * np.cos(om) * np.cos(inc)
    Z = s * np.sin(inc)
    pos = np.column_stack(
        [X, Y * np.cos(eps) - Z * np.sin(eps), Y * np.sin(eps) + Z * np.cos(eps)]
    )
    return (
        np.einsum("ijk,ik->ij", geometry(coords), pos) * MAS / (AU * coords[:, 2, None])
    )


ORB = {
    90482: [2454439.780, 9.5393, 8980, 0, 90.2, 50, 0, 143.1],
    174567: [2455300, 5.750824, 4815, 0.016, 77.4, 2.6, 307, 145],
    120347: [2454300, 5.49389, 5700, 0.008, 17.2, 108.9, 41, 157],
}


def design(jd, coords, pa, curved=True):
    """Six Cartesian state derivatives in the sky plane. Include the leading solar tidal acceleration."""
    uv = geometry(coords)
    dirs = np.stack((np.sin(pa), np.cos(pa)), axis=1)
    ax = (uv * dirs[:, :, None]).sum(1)
    j = (jd - jd.mean())[:, None]
    r = np.median(coords[:, 2])
    g = ax * r / coords[:, 2, None]
    pole = np.cross(uv[:, 0], uv[:, 1]).mean(0)
    pole /= np.linalg.norm(pole)
    h = 0.01720209895**2 / r**3 * (3 * np.outer(pole, pole) - np.eye(3))
    if not curved:
        h *= 0
    return np.c_[g + 0.5 * j**2 * (g @ h), j / 365.25 * (g + j**2 / 6 * (g @ h))]


def refine(table, n):
    """Register the external relative orbit without using Gaia or a mass ratio."""
    v = table[table[:, 0] == n, 1:]

    def delta(p):
        return (
            (relative(v[:, 0], v[:, 1:4], ORB[n], p[0]) - v[:, 4:6])
            / np.maximum(v[:, 6:8], 2)
        ).ravel()

    # A default forward step in degrees loses precision after adding thousands
    # of radians of mean motion. Centered steps span a negligible sky arc.
    def slope(p):
        h = 0.001
        return ((delta(p + h) - delta(p - h)) / (2 * h))[:, None]

    a = least_squares(delta, [0.0], jac=slope, ftol=1e-13)
    assert a.success
    return a.x[0], a.fun @ a.fun


def group(jd):
    assert np.all(np.diff(jd) > 0)
    return np.cumsum(np.r_[0, np.diff(jd) > 1])


MAG = {90482: 2.54, 174567: 1.734, 120347: 2.37}


def beta(n):
    return 1 / (1 + 10 ** (0.4 * MAG[n]))


def signal(x, B, light, width):
    return x * (light * np.exp(-0.5 * (x / width) ** 2) - B)


def load(n, path="scans.csv", *, clean=True):
    a = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf8")
    a = a[(a["mp"] == n) & (a["n"] >= 3)]
    if clean:
        a = a[a["nclean"] >= 3].copy()
        a["al_orbit_residual"] = a["clean"]
    return a


def setup(a, n, phase):
    jd = a["jd"]
    co = np.column_stack([a[k] for k in ["ra", "dec", "delta"]])
    pa = np.deg2rad(a["position_angle_scan"])
    D = design(jd, co, pa)
    xyz = relative(jd, co, ORB[n], phase)
    along = np.column_stack([np.sin(pa), np.cos(pa)])
    x = (along * xyz).sum(1)
    return D, x, a["al_orbit_residual"]


def residual(D, y):
    return y - D @ np.linalg.lstsq(D, y, rcond=None)[0]


def estimate(D, x, y, light, width=55):
    # Unrestricted B means negative values are retained.
    A = np.column_stack([D, -x])
    b = y - signal(x, 0, light, width)
    c = np.linalg.lstsq(A, b, rcond=None)[0]
    err = b - A @ c
    return c[-1], np.sqrt(np.mean(err**2)), err


def calibrate(D, x, y, light):
    widths = np.arange(20, 161)
    b = y[:, None] - signal(x[:, None], 0, light, widths)
    A = np.column_stack([D, -x])
    c = np.linalg.lstsq(A, b, rcond=None)[0]
    err = b - A @ c
    rms = np.sqrt(np.mean(err**2, axis=0))
    j = rms.argmin()
    return widths[j], c[-1, j], rms[j]
