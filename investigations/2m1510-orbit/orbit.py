"""Keplerian relative velocities in km/s. Times are BJD TDB minus 2400000."""

import numpy as np
from scipy.optimize import least_squares

def approx_derivative(fun, x, abs_step):
    """Central differences with explicit physical steps and realized denominators."""
    delta = np.diag(np.broadcast_to(abs_step, np.shape(x)))
    return np.column_stack([
        (fun(x + d) - fun(x - d)) / ((x[i] + d[i]) - (x[i] - d[i]))
        for i, d in enumerate(delta)
    ])

PE = 20.897782
PR = 20.907495
T0 = 57961.53520
INC = np.deg2rad(88.466)
D = 365.25
BAY = [PR, 59070.5568, 0.36035, 284.33, 16.792 * (1 + 1 / 1.0034), -343.0]


def mean_sec(e, w):
    # minimum sky separation near omega + nu = 270 degrees
    f = 1.5 * np.pi - w
    for _ in range(5):
        u = f + w
        f += (
            (1 / np.sin(INC) ** 2 - np.sin(u) ** 2) * e * np.sin(f) / (1 + e * np.cos(f))
            - np.sin(u) * np.cos(u)
        ) * -1
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
    return E - e * np.sin(E)


def rv(t, par):
    p, tp, e, w, k, rate = par
    a = np.deg2rad(w + (np.asarray(t) - tp) / D * rate / 3600)
    M = (np.asarray(t) - tp) * (2 * np.pi / p)
    E = M
    for _ in range(6):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return k * ((np.cos(E) - e) * np.cos(a) - np.sqrt(1 - e**2) * np.sin(E) * np.sin(a)) / (
        1 - e * np.cos(E)
    ) + k * e * np.cos(a)


def ephem(p, e, w, k, rate=0, t0=T0):
    # w defined at eclipse. Match mean interval between eclipses 0 and 100.
    dw = rate / 3600 / D
    m = mean_sec(e, np.deg2rad(w))
    m1 = mean_sec(e, np.deg2rad(w + 100 * p * dw))
    pa = p / (1 + (m1 - m) / (200 * np.pi))
    tp = t0 - pa * m / (2 * np.pi)
    return np.array([pa, tp, e, w + (tp - t0) * dw, k, rate])


def fit(t, y, err=1.0, p=None, anchor=False, rate=0.0, guess=None, sign=False):
    ini = (
        np.array([PE, T0, 0.31, 270.0, 34.0, 0.0])
        if guess is None
        else np.array(guess, dtype=float)
    )
    if p is not None:
        ini[0] = p
    if rate is not None:
        ini[5] = rate
    free = np.array([p is None, not anchor, True, True, True, rate is None])

    def unpack(s):
        z = ini.copy()
        z[free] = s
        if anchor:
            return ephem(z[0], *z[2:])
        return z

    def resid(s):
        v = rv(t, unpack(s))
        return ((v if sign else abs(v)) - y) / err

    # Tiny differences in a rate expressed in arcsec/yr get lost when added to
    # a 5-digit epoch. Use central steps for the post-forecast drift fits.
    def drift_jac(x):
        step = np.array([1.0e-6, 1.0e-5, 1.0e-6, 1.0e-4, 1.0e-4, 1.0])[free]
        return approx_derivative(resid, x, abs_step=step)

    l = least_squares(
        resid,
        ini[free],
        jac=drift_jac if rate is None else "2-point",
        x_scale="jac",
        bounds=(
            np.array([18, T0 - 10, 0.01, 130, 15, -7000])[free],
            np.array([24, T0 + 10, 0.75, 410, 65, 7000])[free],
        ),
    )
    assert l.success
    return unpack(l.x), l.fun, l.jac
