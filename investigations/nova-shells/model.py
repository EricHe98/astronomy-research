"""Complex visibility of a point source plus arbitrary projected ejecta.

For each crossing fit nonnegative fluxes and a common position. All models
are compared on the same five harmonics. The constant sky is orthogonal.
"""

import numpy as np
from scipy.special import j0

from scans import K, unit

RADII = np.arange(10, 411, 5)
PHASE = np.exp(2j * np.pi * np.outer(np.arange(-128, 128) / 256, K))


def rotate_data(v):
    return v[:, None, :] * PHASE


def mixture(v, p, b):
    """Profile over both coefficients at each centering. Return squared
    residual, fitted fraction of extended light and center in window units.
    Inputs N×5 unit data and point response and N×R×5 extended templates
    using the same normalization as the point response (before losing DC).
    """
    d = rotate_data(unit(v))

    # Dot products are real parts of complex scalar products.
    def dot(x, y):
        return x.real @ y.real.swapaxes(1, 2) + x.imag @ y.imag.swapaxes(1, 2)

    norm = np.linalg.norm(b, axis=2)
    h = unit(b)
    p = unit(p)[:, None, :]
    rho = dot(h, p)
    u = dot(p, d)
    w = dot(h, d)
    # If either unconstrained coefficient is negative, take the better boundary ray.
    g = np.maximum(1 - rho * rho, 1.0e-14)
    pos = (w > u * rho) & (u > w * rho)
    proj = np.where(
        pos, u * u + (w - u * rho) ** 2 / g, np.maximum(0, np.maximum(u, w)) ** 2
    )
    j = np.argmax(proj, axis=2)
    take = lambda x: np.take_along_axis(x, j[:, :, None], axis=2)[:, :, 0]
    a1, a2 = take(u), take(w)
    a = np.maximum(a1 - rho[:, :, 0] * a2, 0)
    bcoef = np.maximum(a2 - rho[:, :, 0] * a1, 0) / norm
    fraction = bcoef / np.maximum(a + bcoef, 1.0e-15)
    return np.maximum(1 - take(proj), 0), fraction, (j - 128) / 256


def points(v, p):
    return np.maximum(
        0, 1 - np.max(((unit(v) * unit(p).conj()) @ PHASE.T).real, axis=1) ** 2
    )


def thin(length, r):
    """Fourier transform of a thin circular ring projected onto the scan."""
    return j0(2 * np.pi * np.asarray(r)[..., None] * K / length[:, None, None])


def rings(d, use, r=RADII):
    p = d["lsf"][use]
    return mixture(d["v"][use], p, p[:, None, :] * thin(d["len"][use], r))


def trial(d, use, radius, seed, expanding, clumpy):
    """Forward-inject finite-width emitting knots into held-out real PSFs.
    Weight lost to the central point changes with epoch, even in static trials.
    """
    rng = np.random.default_rng(seed)
    age = d["age"][use]
    pa = np.deg2rad(d["pa"][use])
    length = d["len"][use]
    phi = rng.uniform(0, 2 * np.pi)
    theta = np.arange(64) * (2 * np.pi / 64) + phi
    axis = 0.8 if clumpy else 1
    wt = rng.lognormal(0, 0.8 if clumpy else 0.1, len(theta))
    wt /= wt.sum()
    rr = radius * (1 + rng.normal(0, 0.10, len(theta)))
    dist = rr[None, :] * (
        np.cos(theta) * np.cos(pa[:, None] - phi)
        + axis * np.sin(theta) * np.sin(pa[:, None] - phi)
    )
    if expanding:
        dist *= age[:, None]
    disc = np.exp(2j * np.pi * dist[:, :, None] * K / length[:, None, None])
    vis = np.sum(wt[None, :, None] * disc, axis=1)
    f = np.clip(
        0.6 + 0.27 * (age - 0.95) * (-1) ** seed / 0.55 + rng.normal(0, 0.07, len(age)),
        0.2,
        0.95,
    )
    # Use measured field image, plus independent complex read/photon term.
    z = d["v"][use] * ((1 - f[:, None]) + f[:, None] * vis)
    return unit(z + 0.006 * (rng.normal(size=z.shape) + 1j * rng.normal(size=z.shape)))


def loss(q):
    # Robust norm with a smooth transition at 5% profile mismatch.
    return np.sqrt(q + 0.05**2) - 0.05


def compare(q, age, weights=None):
    """Compare a common size and one scaling with age. No size input."""
    # Parameterize radius at Hubble, keeping trial radii on the computed grid.
    sizes = RADII[(RADII >= 30) & (RADII <= 260)]
    static = q[:, (sizes - RADII[0]) // 5]
    moving = np.array(
        [np.interp(sizes * t, RADII, row) for t, row in zip(age, q, strict=True)]
    )
    a, b = [np.average(loss(x), axis=0, weights=weights) for x in (static, moving)]
    return sizes[a.argmin()], sizes[b.argmin()], a.min() - b.min()


def calibrate(key, d):
    from scans import TRAIN

    sample = ~np.isin(d["id"] % 8, TRAIN)
    null = d["valid"] & sample
    e = np.sqrt(points(d["v"][null], d["lsf"][null]))
    print(key, "held-out point mismatches", len(e), np.percentile(e, [50, 90, 95, 99]))
    out = []
    for i in np.unique(d["id"][null]).astype(int):
        use = d["main"] & (d["id"] == i)
        if use.sum() < 6 or np.ptp(d["age"][use]) < 0.45:
            continue
        p = d["lsf"][use]
        b = p[:, None, :] * thin(d["len"][use], RADII)
        for moving in (False, True):
            for j, radius in enumerate([85, 130, 175]):
                for knots in (False, True):
                    v = trial(
                        d,
                        use,
                        radius,
                        2193 * i + 2 * j + int(knots),
                        moving,
                        knots,
                    )
                    q, _frac, _ = mixture(v, p, b)
                    s, g, delta = compare(q, d["age"][use])
                    out.append(
                        [
                            i,
                            use.sum(),
                            radius,
                            int(knots),
                            int(moving),
                            s,
                            g,
                            delta,
                            np.median(np.sqrt(points(v, p))),
                        ]
                    )
    a = np.asarray(out)
    for m in (0, 1):
        x = a[a[:, 4] == m]
        print(
            key,
            "expanding",
            m,
            "N",
            len(x),
            "delta",
            np.percentile(x[:, 7], [5, 50, 95]),
            "radii ratio",
            np.percentile(x[:, 5 + m] / x[:, 2], [5, 50, 95]),
        )
    cut = max(0, np.percentile(a[a[:, 4] == 0, 7], 95))
    print("Above 95th percentile", cut, [sum(a[a[:, 4] == m, 7] > cut) for m in (0, 1)])
    return a
