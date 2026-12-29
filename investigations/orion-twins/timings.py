"""Timing profiles using one fixed search window for every event."""

from geometry import EPOCH, P, GAP, shape
import numpy as np
import pandas as pd


def centers(t):
    for n in range(
        int(np.floor((min(t) - EPOCH) / P)) - 1, int(np.ceil((max(t) - EPOCH) / P)) + 1
    ):
        for j in [0, 1]:
            c = EPOCH + n * P + j * GAP
            if min(t) - 0.5 < c < max(t) + 0.5:
                yield n, j, c


def curves(t, y, c, j, grid, window=12, order=1, stretch=0.945, omega=220, dt=None):
    x = (t - c) * 24
    keep = abs(x) <= window
    if dt is None:
        dt = 24 * np.median(np.diff(t))
    # Demand both flanks and enough baseline for *either* clock.
    x = x[keep]
    if any(
        np.sum((x >= a) & (x < a + 4)) * dt < 1.9
        for a in [-12, -8, -4, 0, 4, 8]
        if a >= -window and a + 4 <= window
    ):
        return None
    Y = y[keep]
    H = np.vander(x, order + 1)
    M = np.linalg.qr(H)[0]
    Y = Y - M @ (M.T @ Y)
    B = shape((x[:, None] - grid) / stretch, j, omega, dt=dt / stretch)
    B -= M @ (M.T @ B)
    norm = np.sum(B**2, axis=0)
    amp = -(B.T @ Y) / norm[:, None]
    power = norm[:, None] * np.maximum(amp, 0) ** 2
    return amp, power, np.sum(Y**2, axis=0), len(x)


GRID = np.arange(-4, 4.00001, 0.025)


def stats(t, yy, s, **kwargs):
    rows = []
    for n, j, c in centers(t):
        a = curves(t, yy, c, j, GRID, **kwargs)
        if a is None:
            rows.append(dict(s=s, n=n, j=j, c=c, phot=-1, N=0))
            continue
        amp, power, cost, N = a
        for k, peak in enumerate(power.argmax(axis=0)):
            var = (cost[k] - power[peak, k]) / (N - 4)
            chi = (power[peak, k] - power[:, k]) / var
            subset = GRID[chi <= 1]
            rows.append(
                dict(
                    s=s,
                    n=n,
                    j=j,
                    c=c,
                    phot=k,
                    N=N,
                    oc=GRID[peak],
                    err=(subset[-1] - subset[0] + 0.025) / 2,
                    depth=amp[peak, k],
                    sn=(power[peak, k] / var) ** 0.5,
                )
            )
    return pd.DataFrame(rows)
