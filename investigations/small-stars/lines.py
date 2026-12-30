"""Separate a moving cool spectrum from a bright binary or blended field."""

import numpy as np
from scipy.signal import correlate
from extract import template, correlation, library
from orbit import primary, projected, search, shuffled
from obtain import stars

TARGET = 6449358


def bank(x, tempspin, margin=240, replay=False):
    grid = np.arange(np.floor(x[0]), np.ceil(x[-1]) + 1)
    pad = np.arange(grid[0] - margin, grid[-1] + margin + 1)
    t, g, spin = tempspin
    z = (library if replay else template)(pad, t, g, spin)
    return pad, z


def line(x, v, params, replay=False):
    grid, t = bank(x, params, replay=replay)
    return np.interp(x - v, grid, t)


def residual(
    x,
    y,
    w,
    va,
    vc,
    prior=(6200, 4.0, 18),
    stationary=(5200, 4.5, 6),
    cold=(3900, 4.5, 6),
    extra=None,
    replay=False,
    mask=True,
):
    # Profile the primary and contaminant with local velocity and width freedom.
    # A second response channel is used to propagate injections through this fit.
    if w.sum() == 0:
        return np.zeros((3, 481))
    base = [np.ones_like(x)]
    for vel, par, step, other in [
        (va, prior, 7, (6600, 4.0, 20)),
        (vc, stationary, 4, (4500, 4.5, 5)),
    ]:
        if par is None:
            continue
        wave, temp = bank(x, par, replay=replay)
        base.extend([np.interp(x - vel - d, wave, temp) for d in (0, -step, step)])
        base.append(line(x, vel, other, replay=replay))
    valid = w > 0
    s = np.sqrt(w[valid])
    A = np.array(base).T[valid] * s[:, None]
    U, d, _ = np.linalg.svd(A, full_matrices=False)
    U = U[:, d > d[0] * 1e-8]
    Y = y[valid] * s
    X = np.zeros_like(Y) if extra is None else extra[valid] * s
    Y -= U @ (U.T @ Y)
    X -= U @ (U.T @ X)
    grid, t = bank(x, cold, replay=replay)
    z = x[valid] - grid[240]
    j = z.astype(int)
    f = z - j
    # FFT correlations. Include the cross term in the squared interpolant.
    size = len(grid) - 480

    def scatter(v):
        return np.bincount(j, weights=(1 - f) * v, minlength=size) + np.bincount(
            j + 1, weights=f * v, minlength=size
        )

    def cross(a, b):
        return correlate(a, b, mode="valid", method="fft")[::-1]

    def dot(v):
        return cross(t, scatter(v * s))

    power = cross(t * t, scatter(s * s)) - cross(
        np.diff(t) ** 2, np.bincount(j, weights=f * (1 - f) * s * s, minlength=size - 1)
    )
    power -= sum(dot(u) ** 2 for u in U.T)
    assert np.min(power) > -1e-5
    # Suppress velocities a resolution element or two from either bright line.
    v = np.arange(-240, 241)
    away = (np.abs(v - va) > 26) & (np.abs(v - vc) > 26)
    if not mask:
        away = np.ones_like(away)
    return np.array([dot(Y), np.maximum(power, 0.0), dot(X)]) * away


def profiles(b, u, params, extra=None, **kwargs):
    g, k, c = params
    arr = np.array(
        [
            [
                residual(
                    *q,
                    g + k * u[i],
                    c,
                    extra=None if extra is None else extra[i][a],
                    **kwargs
                )
                for a, q in enumerate(night)
            ]
            for i, night in enumerate(b)
        ]
    )
    return arr.transpose(2, 1, 0, 3)


def inject(m, b, num, training=None, blend=False):
    u = projected(m[:, 0], stars().loc[TARGET])
    # Inject a mismatched triple into real spectra with their original noise.
    b = b.copy()
    ref = -44.0 + num * 6
    ka = 28.0 + (num % 5) * 4
    kb = 59.0 + num * 6
    rng = np.random.default_rng(211 + num)
    extra = []
    for i, z in enumerate(u):
        extra.append([])
        for x, y, w in b[i]:
            y0 = 0.70 * line(x, ref + ka * z, (6600, 4.0, 15))
            if blend:
                # The field star supplies the third spectrum. Restore nominal
                # noise after dilution. Some field stars are themselves binaries.
                y *= 0.25
                y += rng.normal(size=len(y)) * np.sqrt(
                    (1 - 0.25**2) / np.maximum(1.0, w)
                )
            else:
                y += 0.22 * line(x, ref + (-1) ** num * 8, (4800, 4.5, 4))
            y += y0
            extra[-1].append(line(x, ref - kb * z, (4200, 4.5, 10)))
    tr = correlation(b).sum(1)
    a = primary(tr, u) if training is None else primary(tr[training], u[training])
    p = profiles(b, u, a, extra)
    return np.r_[ref, ka, kb, a], u, p.sum(axis=1) if training is None else p
