"""Extract curved disk ridges without input feature positions."""

import numpy as np
from scipy.ndimage import gaussian_filter1d as blur
from scipy.ndimage import map_coordinates
from scipy.signal import find_peaks

from stis import U, r, z


def spine(image, mode=0):
    # Smooth along the disk only. Simultaneous robust vertical fits for the columns.
    finite = np.isfinite(image)
    w = blur(finite * 1.0, 1.5, axis=1)
    d = blur(np.nan_to_num(image), 1.5, axis=1) / np.maximum(0.001, w)
    g = (w > 0.35) & (np.abs(z[:, None]) < 0.39)
    valid = (
        (g.sum(0) >= 16)
        & ((g & (np.abs(z[:, None]) < 0.12)).sum(0) >= 5)
        & (abs(r) > 0.48)
        & (abs(r) < 3.9)
    )
    h = np.full(len(r), np.nan)
    if not valid.any():
        return h
    x = z[None, :]
    y = d[:, valid].T
    use = g[:, valid].T
    y = y / np.maximum(1e-5, np.max(abs(y) * use, axis=1))[:, None]
    par = np.tile([1.0, 0, 0.10, 0], (len(y), 1))
    for _ in range(16):
        a, b, s, c = par.T[:, :, None]
        u = (x - b) / s
        k = 1 / (1 + u * u) if mode else np.exp(-u * u / 2)
        dk = 2 * k * k if mode else k
        m = a * k + c
        J = np.stack([k, a * dk * u / s, a * dk * u**2 / s, np.ones_like(k)], axis=2)
        wj = J.swapaxes(1, 2) * (use / np.hypot(1, (y - m) / 0.12))[:, None, :]
        delta = np.linalg.solve(wj @ J + 1e-5 * np.eye(4), wj @ (y - m)[:, :, None])[
            :, :, 0
        ]
        par += (
            np.clip(delta, [-0.4, -0.055, -0.034, -0.4], [0.4, 0.055, 0.034, 0.4])
            * 0.82
        )
        par = np.clip(par, [0, -0.24, 0.05, -1.5], [3, 0.24, 0.21, 1])
    a, b, s, c = par.T
    h[valid] = np.where((a > 0.18) & (abs(b) < 0.239), b, np.nan)
    return h


def peaks(h, side=1):
    x = r * side
    j = np.argsort(x)
    x = x[j]
    h = h[j]
    g = np.isfinite(h)
    if g.sum() < 4:
        return np.empty((0, 3))
    hh = blur(np.interp(x, x[g], h[g]), 2.0)
    k, props = find_peaks(hh, distance=10, prominence=0.012)
    out = []
    for i, p in zip(k, props["prominences"]):
        if x[i] < 0.65 or x[i] > 3.6 or not g[i] or hh[i] < 0.009:
            continue
        a, b, c = hh[i - 1 : i + 2]
        out.append([x[i] + 0.0125 * (a - c) / (a - 2 * b + c), b, p])
    return np.array(out).reshape(-1, 3)


def bend(h):
    finite = np.isfinite(h)
    h = blur(np.interp(r, r[finite], h[finite]), 2.0)
    b = h - 0.5 * (np.roll(h, 10) + np.roll(h, -10))
    return b


def local(h):
    b = bend(h)
    l = find_peaks(b, distance=6)[0]
    l = l[(r[l] >= 1.20 - 1e-6) & (r[l] <= 2.65) & (b[l] > 0)]
    return np.column_stack([r[l], 1000 * b[l]])


def recovery(cubes):
    rng = np.random.default_rng(5233)
    tests = []
    null = []
    for j, epoch in enumerate(cubes):
        back = epoch[:, ::-1]
        for sign in (1, -1):
            data = back if sign == 1 else back[::-1]
            pk = peaks(spine(data))
            null.append((j, sign, pk))
            target = rng.uniform(1.1, 2.85, 40)
            for i, x0 in enumerate(target):
                height = [0.045, 0.085][i % 2]
                a, b = rng.uniform(0.26, 0.48, 2)
                u = np.clip((U - x0) / np.where(U < x0, a, b), -1, 1)
                # Compact asymmetric warp transported through real opposite-side residuals.
                co = np.indices(data.shape, dtype=float)
                co[0] -= height * np.cos(np.pi / 2 * u) ** 2 / 0.025
                image = map_coordinates(data, co, order=1, cval=np.nan)
                peaks_inj = peaks(spine(image))
                err = min(peaks_inj[:, 0] - x0, key=abs, default=np.inf)
                tests.append(
                    (j, sign, height, x0, err, np.any(np.abs(pk[:, 0] - x0) < 0.15))
                )
    return null, np.array(tests)
