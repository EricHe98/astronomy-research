"""Injection and control tests established before measuring the primary contrast."""

import numpy as np
from scipy.ndimage import gaussian_filter, shift

from motion import correlate
from register import AXIS, CROSS, DX


def field(ties, axis=AXIS):
    d = ties[:, 5:7] - ties[:, :2]
    keep = (ties[:, [4, 9]].max(axis=1) < 3.6) & (
        np.abs(np.log(ties[:, 7] / ties[:, 2])) < np.log(1.7)
    )

    def pairs(use):
        pos = ties[use, :2]
        mu = d[use]
        i, j = np.triu_indices(len(mu), 1)
        near = np.linalg.norm(pos[i] - pos[j], axis=1) < 20
        return (mu[i] - mu[j])[near] @ axis

    broad = pairs(np.ones(len(keep), bool))
    tight = pairs(keep)
    floor = max(
        0.020, np.sqrt(np.mean(tight**2)) if len(tight) >= 3 else np.std(d @ axis)
    )
    return floor, broad, tight, keep


def calibration(images, band, M=24, sites=(3, 4, 5, 6)):
    # Test equal and unequal movements against real nearby shock textures.
    rng = np.random.default_rng(7713)
    dx = DX[band]
    out = []
    for gap in (0.0, 0.128):
        for i in range(M):
            est = []
            for j in range(2):
                idx = sites[(2 * i + j) % len(sites)]
                a = images[idx, 0].astype(float)
                real = (
                    AXIS * (0.118 + (0.5 - j) * gap)
                    + rng.uniform(-0.035, 0.035) * CROSS
                )
                y, x = (np.indices(a.shape) - len(a) // 2) * dx
                noise = np.std(
                    (a - gaussian_filter(a, 0.04 / dx))[np.hypot(x, y) < 1.5]
                )
                offset = shift(a, real[::-1] / dx, order=3, mode="nearest")
                # A changing envelope, variable blur and correlated noise
                pos = rng.uniform(-1.0, 1.0, 2)
                scale = rng.uniform(0.75, 1.35) * (
                    1 + 0.17 * np.tanh((pos[0] * x + pos[1] * y) / 0.45)
                )
                after = gaussian_filter(offset, rng.uniform(0.01, 0.06) / dx) * scale
                after += gaussian_filter(rng.normal(0, noise * 1.7, size=a.shape), 0.75)
                after += np.std(a) * rng.uniform(-0.2, 0.2) * (x + y)
                m = correlate(np.stack([a, after]), dx, 1.3 if idx >= 7 else 0.75)
                est.append(m[:2] @ AXIS)
            out.append([gap, i, *est, est[0] - est[1]])
    return np.array(out)
