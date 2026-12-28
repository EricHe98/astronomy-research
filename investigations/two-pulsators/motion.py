"""Project a published light-time or velocity orbit onto Gaia's scan directions."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar

AU = 499.004784
YEAR = 365.25


def split(x):
    day = np.floor(x[:, 0] - 0.5)
    edge = int(0.75 * len(x))
    return day < day[edge]


def plate(x):
    pa = np.deg2rad(x[:, 1])
    cs = np.c_[np.cos(pa), np.sin(pa)]
    return np.c_[cs, cs * ((x[:, 0] - 5750.0) / YEAR)[:, None], x[:, 2]]


def ellipse(t, r, shift=0):
    mean = 2 * np.pi * ((t - (r.tp - 2450000)) / r.P + shift)
    e = r.e
    a = mean + 0.85 * np.sign(np.sin(mean)) * e
    for _ in range(12):
        a -= (a - e * np.sin(a) - mean) / (1 - e * np.cos(a))
    assert np.max(abs(a - e * np.sin(a) - mean)) < 1.0e-8
    u = np.cos(a) - e
    v = np.sqrt(1 - e * e) * np.sin(a)
    return u * np.cos(r.w) - v * np.sin(r.w), u * np.sin(r.w) + v * np.cos(r.w)


def geometry(x, r, shift=0):
    base = plate(x)
    u, v = ellipse(x[:, 0], r, shift)
    return base, np.c_[u[:, None] * base[:, :2], v[:, None] * base[:, :2]]


def masses(r, ci):
    total = ((r.a1 + r.a2) / AU) ** 3 / (r.P / YEAR) ** 2
    factor = np.maximum(1.0 - np.asarray(ci) ** 2, 0.0) ** 1.5
    with np.errstate(divide="ignore"):
        m = total / factor
    return m * r.a2 / (r.a1 + r.a2), m * r.a1 / (r.a1 + r.a2)


def model(x, r, kind="free", ci=0.0, shift=0.0):
    b, h = geometry(x, r, shift)
    if kind == "base":
        return b
    if kind == "acc":
        h = b[:, 2:4] * ((x[:, 0] - 5750) / YEAR)[:, None]
    if kind == "annual":
        u = 2 * np.pi * x[:, 0:1] / YEAR
        h = np.c_[b[:, :2] * np.cos(u), b[:, :2] * np.sin(u)]
    if kind == "locked":
        h = h[:, :2] + ci * h[:, [3, 2]] * [1, -1]
    return np.c_[b, h]


def solve(a, y, err):
    u = a / err[:, None]
    b, _, rank, _ = np.linalg.lstsq(u, y / err, rcond=None)
    # The annual parallax column is nearly degenerate with the annual rival.
    if rank != a.shape[1]:
        raise ValueError("singular sky fit")
    res = y - a @ b
    return b, res, np.sum((res / err) ** 2)


@dataclass
class Orbit:
    chi: float
    plx: float
    axis: float
    ci: float
    pred: np.ndarray

    @property
    def inc(self):
        return np.rad2deg(np.arccos(abs(self.ci)))


def fit(x, r, kind="free", floor=0.15, train=None, shift=0.0):
    train = np.ones(len(x), bool) if train is None else train
    y = x[train, 3]
    err = np.hypot(x[train, 4], floor)
    axis = ci = np.nan
    if kind == "locked":
        base, h = geometry(x, r, shift)

        def loss(c):
            a = np.c_[base, h[:, :2] + c * h[:, [3, 2]] * [1, -1]]
            return solve(a[train], y, err)[2]

        g = np.linspace(-1, 1, 21)
        vals = [loss(c) for c in g]
        opts = [(vals[0], -1.0), (vals[-1], 1.0)]
        for i in range(1, len(g) - 1):
            if vals[i] <= min(vals[i - 1], vals[i + 1]):
                best = minimize_scalar(
                    loss, bounds=(g[i - 1], g[i + 1]), method="bounded"
                )
                assert best.success
                opts.append((best.fun, best.x))
        ci = min(opts)[1]
    a = model(x, r, kind, ci, shift)
    b, _, chi = solve(a[train], y, err)
    if kind == "free":
        mat = b[5:].reshape(2, 2)
        axis = np.linalg.norm(mat, ord=2)
        ci = np.clip(np.linalg.det(mat) / axis**2, -1.0, 1.0)
    if kind == "locked":
        axis = np.linalg.norm(b[5:])
    return Orbit(chi, b[4], axis, ci, a @ b)


def brief(x, r):
    base = fit(x, r, "base")
    free = fit(x, r)
    tied = fit(x, r, "locked")
    print(
        r.KIC,
        len(x),
        np.round(
            [
                base.chi - free.chi,
                free.chi,
                free.inc,
                *masses(r, free.ci),
                free.axis,
                free.plx,
                tied.chi - free.chi,
                tied.inc,
                *masses(r, tied.ci),
                tied.axis / tied.plx,
            ],
            3,
        ),
    )
