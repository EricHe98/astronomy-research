"""Clock geometry. Time in BJD(TDB) - 2450000 unless stated."""

import numpy as np
from scipy.optimize import minimize_scalar
from benchmark import cyc

EPOCH = 3376.74284
P = 9.77959835
GAP = 3.244
ECC = 0.3216
INC = np.deg2rad(88.49)
W0 = 215.3
RADIUS = 0.690 * 0.00465047 * np.sin(INC) / 0.0407
RATIO = 0.54 / 0.69


def overlap(z, k):
    """Intersection area of disks with radii 1 and k."""
    x = np.clip(z, abs(1 - k) + 1e-9, 1 + k - 1e-9)
    a = (1 + x * x - k * k) / (2 * x)
    return (
        np.arccos(a)
        + k * k * np.arccos((x - a) / k)
        - x * np.sqrt(np.maximum(0, 1 - a * a))
    )


def shape(h, j, omega=W0, dt=0, r=RADIUS, k=RATIO, inc=INC, e=ECC):
    """Symmetric constant projected speed at conjunction, box-integrated."""
    fac = 1 + (-1) ** j * e * np.sin(np.deg2rad(omega))
    b = (1 - e * e) / fac * np.cos(inc) / r
    v = 2 * np.pi / (24 * P) * fac / np.sqrt(1 - e * e) / r
    h = np.asarray(h)
    if dt:
        h = h[..., None] + (np.arange(9) - 4) * dt / 9
    y = overlap(np.hypot(b, h * v), k) / overlap(b, k)
    return y.mean(-1) if dt else y


def interval(w, e=ECC, inc=INC, period=P):
    """Time between successive projected minima, including noncentrality."""
    w = np.deg2rad(np.asarray(w))
    u = np.array([np.pi / 2, 1.5 * np.pi]).reshape(
        (2,) + (1,) * w.ndim
    ) + np.zeros_like(w)
    for _ in range(6):
        f = u - w
        a = 1 + e * np.cos(f)
        b = 1 - (np.sin(inc) * np.sin(u)) ** 2
        da = -e * np.sin(f)
        db = -np.sin(inc) ** 2 * np.sin(2 * u)
        grad = a * db - 2 * b * da
        den = (
            -2 * a * np.sin(inc) ** 2 * np.cos(2 * u) - da * db + 2 * b * e * np.cos(f)
        )
        u -= grad / den
    f = u - w
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
    m = E - e * np.sin(E)
    return ((m[1] - m[0]) / (2 * np.pi) % 1) * period


def prediction(years, rate):
    return (interval(W0 + rate * years) - interval(W0)) * 24


def orbit(gaps):
    """Fit intercept at the original reference date and signed apsidal rate."""
    x, y, s = np.array(gaps).T

    def loss(rate):
        offset = y - prediction(x, rate)
        a = np.average(offset, weights=s**-2)
        return np.sum(((offset - a) / s) ** 2), a

    grid = np.linspace(-1, 1, 2001)
    Y = y - prediction(x, grid[:, None])
    cost = np.sum(
        ((Y - np.average(Y, axis=1, weights=s**-2)[:, None]) / s) ** 2, axis=1
    )
    j = cost.argmin()
    rate = minimize_scalar(
        lambda r: loss(r)[0],
        bounds=(max(-1, grid[j] - 0.003), min(1, grid[j] + 0.003)),
        method="bounded",
    ).x
    return np.array([loss(0)[1], loss(rate)[1], rate, loss(0)[0], loss(rate)[0]])


def score(z, years, gap, sig):
    static, base, rate = z[:3]
    moving = base + prediction(years, rate)
    return ((gap - static) ** 2 - (gap - moving) ** 2) / sig**2
