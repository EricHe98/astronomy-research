"""Translate whole eclipse trains across the observed field fluctuations."""

from timings import GRID, centers, curves
from geometry import ECC, INC, RADIUS, RATIO, P, GAP, cyc
import numpy as np


def artificial(h, j, dt, rng):
    # Independent integration of limb-darkened stellar annuli occulted by
    # a disk. Perturb size, impact parameter, projected velocity and intensity.
    frac = 1 + (-1) ** j * ECC * np.sin(np.deg2rad(220))
    b = (1 - ECC**2) / frac * np.cos(INC) / RADIUS + rng.uniform(-0.05, 0.05)
    v = (
        2
        * np.pi
        / (24 * P)
        * frac
        / np.sqrt(1 - ECC**2)
        / RADIUS
        * rng.uniform(0.95, 1.05)
    )
    # A is longer and shallower: larger component eclipsed.
    radius, other = (1, RATIO) if j == 0 else (RATIO, 1)
    x = np.sqrt((np.arange(80) + 0.5) / 80) * radius
    intensity = 1 - rng.uniform(0.2, 0.85) * (1 - np.sqrt(1 - (x / radius) ** 2))
    u = h[:, None] + dt * np.linspace(-0.4, 0.4, 5)
    sep = np.hypot(b, v * u)
    mu = (sep[..., None] ** 2 + x * x - other**2) / (2 * sep[..., None] * x)
    occult = (np.arccos(np.clip(mu, -1, 1)) @ intensity).mean(axis=1)
    return occult / occult.max()


def translate(t, y, s, change=0, steps=192):
    # Fixed period, shifts spaced uniformly in phase. Different noise
    # realizations are NOT implied by overlapping placements.
    rng = np.random.default_rng(24000 + s)
    dt = np.median(np.diff(t)) * 24
    out = []
    for delta in np.arange(steps) * P / steps:
        if min(abs(cyc(delta + k * GAP, P)) for k in [-1, 0, 1]) < 0.92:
            continue
        est = [[], []]
        spot = rng.uniform(-0.22, 0.22, 2)
        shifts = [rng.uniform(0, 2 * np.pi) for _ in range(2)]
        for n, j, c in centers(t - delta):
            h = (t - delta - c) * 24
            m = abs(h) < 12
            if m.sum() * dt < 12:
                continue
            a = y[m, 0]
            x = h[m]
            off = (2 * j - 1) * change / 2
            dip = artificial(x - off, j, dt, rng)
            depth = [6, 8][j] * rng.uniform(0.85, 1.15)
            # Smooth asymmetric surface brightness and rotation. Preserve
            # cross-event phase coupling at the two observed spin periods.
            spin = sum(
                0.5 * np.cos(2 * np.pi * t[m] / p + ph)
                for p, ph in zip([3.293, 14.05], shifts)
            )
            sim = a - depth * dip * (1 + spot[j] * np.tanh((x - off) / 2)) + spin
            f = curves(x / 24, np.c_[sim, a], 0, j, GRID[::4], dt=dt)
            if f is None:
                continue
            amp, powr, cost, N = f
            ix = powr.argmax(axis=0)
            sn = np.sqrt((N - 4) * powr[ix[1], 1] / (cost[1] - powr[ix[1], 1]))
            est[j].append((GRID[::4][ix[0]], sn))
        if all(est):
            a, b = [np.array(q) for q in est]
            out.append(
                (
                    delta,
                    len(a),
                    len(b),
                    b[:, 0].mean() - a[:, 0].mean() - change,
                    min(a[:, 1].mean(), b[:, 1].mean()),
                )
            )
    return np.array(out)
