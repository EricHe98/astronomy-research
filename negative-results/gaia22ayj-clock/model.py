"""Exposure-averaged clock fits. Period offsets in ms, derivative in 1e-12 s/s."""

from pathlib import Path

import numpy as np
from scipy.optimize import minimize, minimize_scalar

BASE = 561.522462048
RATE = 2.89
HERE = Path(__file__).resolve().parent
RATES = {"steady": 0.0, "reported": RATE, "free": None}


def setup(d):
    d = d.copy()
    d["night"] = np.floor(d.mjd - 0.5).astype(int)
    d["season"] = np.floor((d.mjd - 57935) / 365.25).astype(int) + 2017
    d["event"] = (d.mjd >= 59639) & (d.mjd < 59677)
    return d


def clock(t, x, q):
    cycles = ((t - 59000.0) * 86400) / (BASE + 0.001 * x)
    return cycles - 0.5 * q * 1e-12 * cycles**2


def ramp(k, period, dt=1.5349, reads=75):
    """Uniform slope fit to equally spaced charge reads, centered at mid-ramp."""
    j = np.arange(1, reads)
    weight = j * (reads - j)
    phase = (j - reads / 2) * (2*np.pi*k*dt/period)
    return np.sinc(k*dt/period) * np.average(np.cos(phase), weights=weight)


def basis(phase, duration, period, h=2, sur=False):
    cols = [np.ones_like(phase)]
    for k in range(1, h + 1):
        a = k * 2 * np.pi * phase
        scale = ramp(k, period) if sur else np.sinc(k * duration / period)
        cols.extend((scale * np.cos(a), scale * np.sin(a)))
    return np.stack(cols, axis=-1)


class Fit:
    def __init__(self, d, floor=0.15, h=2, flux=False, group="oid"):
        self.d, self.h = d, h
        self.t = d.t.to_numpy()
        self.dt = d.exptime.to_numpy()
        self.y = d.mag.to_numpy()
        self.s = np.hypot(d.magerr.to_numpy(), floor)
        self.groups = [np.flatnonzero(d[group].to_numpy() == k) for k in sorted(d[group].unique())]
        if flux:
            self.y = 10 ** (-0.4 * (self.y - d.groupby("oid").mag.transform("median").to_numpy()))
            self.s = np.hypot(0.921034 * self.y * d.magerr.to_numpy(), floor)

    def design(self, x, q):
        return basis(clock(self.t, x, q), self.dt, BASE + 0.001 * x, self.h)

    def model(self, x, q, y=None):
        if y is None:
            y = self.y
        X = self.design(x, q)
        pred = np.zeros_like(y, dtype=float)
        coeff = []
        for i in self.groups:
            a = np.linalg.lstsq(X[i] / self.s[i, None], y[i] / self.s[i], rcond=None)[0]
            pred[i] = X[i] @ a
            coeff.append(a)
        return pred, np.array(coeff)

    def cost(self, x, q, y=None):
        if y is None:
            y = self.y
        return np.sum(((y - self.model(x, q, y)[0]) / self.s) ** 2)

    def grid(self, xs, qs, y=None, block=128):
        # QR of weighted design applied to a batch of independent trial curves.
        # Columns of y use the same cadence and errors. Remove a constant per group.
        if y is None:
            y = self.y[:, None]
        y = y.copy()
        for ix in self.groups:
            y[ix] -= np.mean(y[ix], axis=0)
        w = y / self.s[:, None]
        grid = np.empty((len(xs) * len(qs), y.shape[1]))
        for lo in range(0, len(grid), block):
            sl = np.arange(lo, min(lo + block, len(grid)))
            x, q = xs[sl // len(qs)], qs[sl % len(qs)]
            X = self.design(x[:, None], q[:, None]) / self.s[None, :, None]
            grid[sl] = np.sum(w * w, axis=0)
            for ix in self.groups:
                a = np.linalg.qr(X[:, ix, :])[0]
                flat = np.ascontiguousarray(a.transpose(0, 2, 1)).reshape(-1, len(ix))
                b = (flat @ w[ix]).reshape(len(sl), a.shape[-1], -1)
                grid[sl] -= np.einsum("ijk,ijk->ik", b, b)
        return grid.reshape(len(xs), len(qs), -1)

    def refine(self, x, q, free, y=None):
        def f(p):
            return self.cost(p[0], p[1] if free else q, y)

        if free:
            m = minimize(
                f,
                [x, q],
                method="Nelder-Mead",
                bounds=[(x - 0.4, x + 0.4), (-15.0, 15.0)],
                options={
                    "xatol": 1e-7,
                    "fatol": 1e-6,
                    "initial_simplex": [
                        [x, q],
                        [x + 0.02, q],
                        [x, q + 0.2 if q < 14.8 else q - 0.2],
                    ],
                },
            )
            assert m.success, m.message
            return [*m.x, m.fun]
        m = minimize_scalar(
            lambda z: f([z]), bounds=(x - 0.2, x + 0.2), method="bounded", options={"xatol": 1e-8}
        )
        assert m.success
        return [m.x, q, m.fun]


def mesh():
    return np.arange(-400, 401) * 0.05, np.sort(np.r_[np.arange(-30, 31) * 0.5, RATE])
