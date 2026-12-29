"""Compare an advancing profile with stationary structure and changing depth."""

import numpy as np

from measure import by_roll, combine, metric, perturb, profiles
from stis import wrap


def rotate(x, d):
    # Positive rotation moves a point toward larger sky position angle.
    a = int(np.floor(d / 5))
    frac = d / 5 - a
    if frac == 0:
        return np.roll(x, a)
    return (1 - frac) * np.roll(x, a) + frac * np.roll(x, a + 1)


def fit(x, y):
    a = x - x.mean()
    b = y - y.mean()
    gain = max(0.0, (a @ b) / (a @ a))
    return np.sqrt(np.mean((gain * a - b) ** 2)), gain


def lag(x, y):
    offsets = np.array([0, 22.9, -22.9])
    q = np.stack([rotate(x, d) for d in offsets])
    valid = np.isfinite(y) & np.all(np.isfinite(q), axis=0)
    costs = np.array([fit(z[valid], y[valid]) for z in q])
    shifts = np.arange(-180, 180, 5)
    free = []
    for d in shifts:
        z = rotate(x, d)
        m = np.isfinite(z + y)
        free.append([d, m.sum(), *fit(z[m], y[m])])
    best = min(free, key=lambda v: v[2])
    return np.r_[valid.sum(), costs[:, 0], best[:3]], np.array(free)


def compare(p, q):
    pairs = [(combine(p), combine(q))] + [
        (v, w) for v in by_roll(p) for w in by_roll(q)
    ]
    return np.array([lag(v, w)[0] for v, w in pairs]), lag(*pairs[0])[1]


def gate(rows, rho):
    p = profiles(rows, rho)
    q = metric(combine(p))
    rolls = np.array([metric(v) for v in by_roll(p)])
    masks = np.array([metric(combine(v)) for v in np.split(p, 2)])
    stress = perturb(rows, rho)
    shift = np.max(abs(np.vstack([rolls, stress, masks])[:, 3] - q[3]))
    checks = [
        np.all(q[6:] >= 5),
        abs(q[3]) > 0.1,
        len(rolls) == 2 and np.all(rolls[:, 6:] >= 3),
        np.all(rolls[:, 3] * q[3] > 0),
        np.all(stress[:, 3] * q[3] > 0),
        abs(wrap(q[4] - 10)) <= 30,
        abs(wrap(q[5] - 233)) <= 40,
    ]
    return q, rolls, masks, stress, np.array(checks), max(0.10, shift)
