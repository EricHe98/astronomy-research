"""Finite source, opaque lens, geometric optics. The primary estimator is a box."""

import numpy as np

from pulse import P, W

C = 299792.458  # km/s
RG = 1.476625  # solar GM/c^2, km
RSUN = 695700  # km


def scale(mass=1.22, rstar=1.08, duration=W):
    rs = rstar * RSUN
    sep = 17.936 * C  # a sin i at conjunction
    # Projected separation^2 = (a cos i)^2 + (a sin i sin phase)^2.
    b = np.sqrt(1 - (sep * np.sin(np.pi * duration / P) / rs) ** 2)
    re = np.sqrt(4 * mass * RG * sep)
    return rs, b, re, sep


def profile(radius=3580, u=0.2, dt=120, mass=1.22, rstar=1.08, duration=W):
    """Integrate images of each surface element in lens-centered polar annuli.
    Return seconds, ppm. Linear limb darkening, circular orbit near inferior conjunction.
    """
    rs, b, re, sep = scale(mass, rstar, duration)
    r = radius / re
    assert 0 <= r < 1
    # Image radii in units of R_E. Major image never occulted. Minor is
    # blocked for y>1/r-r. Integrate to 400 R_E, with a break at the edge.
    stop = min(400, 1 / r - r) if r else 400.0
    edges = np.unique(np.r_[0, np.geomspace(0.0001, 400, 320), stop])
    y = (edges[1:] + edges[:-1]) / 2
    g = np.sqrt(y * y + 4)
    # y times excess magnification of one image, rationalized.
    weight = (
        2 * np.diff(edges) / (g * (y * y + 2 + y * g)) * (1 + (y < stop).astype(float))
    )
    rho = y * re / rs
    a, w = np.polynomial.legendre.leggauss(16)
    sec = np.arange(0, 4501, 5.0)
    z = np.hypot(b, sep * np.sin(2 * np.pi * sec / 86400 / P) / rs)

    def flux(z):
        alpha = np.arccos(np.clip((z**2 + rho**2 - 1) / (2 * z * rho), -1, 1))
        phi = alpha[:, None] * (1 + a) * 0.5
        mu = np.sqrt(
            np.maximum(
                0, 1 - z * z - rho[:, None] ** 2 + 2 * z * rho[:, None] * np.cos(phi)
            )
        )
        avg = (1 - u) + u * (mu @ w) / 2
        return 2e6 * (re / rs) ** 2 * ((alpha / np.pi * avg) @ weight) / (1 - u / 3)

    mag = np.array([flux(d) for d in z])
    sub = (np.arange(41) - 20) * dt / 41
    return sec, np.interp(abs(sec[:, None] + sub), sec, mag, right=0).mean(1)


def predict(t, template, t0, p=P):
    sec, mag = template
    return np.interp(abs((t - t0 + p / 2) % p - p / 2) * 86400, sec, mag, right=0)


def inject(bench, n=256):
    """Simulate a drifting 1.4 d waveform in real TESS backgrounds.
    Twin runs differ only by the light-bending pulse.
    """
    from pulse import SPIN, T0, combine, fit

    rng = np.random.default_rng(49798)
    template = profile()
    order = np.array([2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16])
    amplitude = np.array([601, 197, 821, 268, 324, 106, 417, 207, 162, 99, 58])
    runs = []
    for _ in range(n):
        sectors = rng.choice(sorted(bench), 4, replace=False)
        t0 = T0 + rng.uniform(0, P)
        row = []
        for s in sectors:
            t, y, dt = bench[s]
            # Remove actual lens and secondary windows before planting a mock binary.
            k = (
                abs((t - 21.28068 + 21.705295 / 4) % (21.705295 / 2) - 21.705295 / 4)
                > 0.18
            )
            t = t[k]
            spin = ((t - t.mean()) / SPIN)[:, None]
            drift = rng.normal(0, 0.02, len(order))
            phase = (
                spin * order
                + rng.uniform(0, 1, len(order))
                + (t - t.mean())[:, None] * drift / 5
            )
            eta = ((t - t0) / P)[:, None]
            base = (
                y[k]
                + np.cos(2 * np.pi * phase) @ amplitude
                + np.cos(2 * np.pi * eta * np.arange(1, 3)) @ [-563, -3661]
            )
            extra = predict(t, template, t0)
            row.append([fit((t, base + q, dt), t0=t0) for q in (0.0, extra)])
        runs.append(combine(np.array(row).transpose(1, 0, 2)))
    return np.array(runs)
