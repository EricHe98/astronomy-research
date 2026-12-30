"""Forecast the transverse motion of a fitted ballistic cone, in arcsec."""

import numpy as np
from scipy.optimize import least_squares
from reduce import centers, ANGLE

C = 0.306601394  # pc / Julian year
MODELS = [(60.0, 38.0), (66.0, 50.0)]


def beam(
    x, axis, phase, period, inc, hand, delay=True, dist=7.0, beta=0.8, cone=4.5, dt=0.0
):
    # tau is time between observed launch and observed position (in years).
    # n1 increases sky inclination and n2 increases PA. n3 is toward the observer.
    p, i, a = map(np.deg2rad, [axis - ANGLE, inc, cone])
    speed = C * beta / (dist * 1000) * 206264.806
    ci, si, ca, sa, cp, sp = (
        np.cos(i),
        np.sin(i),
        np.cos(a),
        np.sin(a),
        np.cos(p),
        np.sin(p),
    )

    def point(t):
        arg = phase + hand * 2 * np.pi * (dt - t) / period
        b = sa * np.cos(arg)
        n1 = si * ca + ci * b
        n2 = sa * np.sin(arg)
        n3 = ci * ca - si * b
        scale = speed * t / (1 - beta * n3 if delay else 1.0)
        return scale * (cp * n1 - sp * n2), scale * (sp * n1 + cp * n2)

    t = x / speed / si * (1 - beta * ci if delay else 1.0)
    # A small-cone fixed-point iteration can stall at the outer end.
    # Bracket each crossing, checking for folded rays separately.
    lo = t * 0
    hi = t * 2
    for _ in range(36):
        t = (lo + hi) / 2
        u, v = point(t)
        lo = np.where(u < x, t, lo)
        hi = np.where(u >= x, t, hi)
    t = (lo + hi) / 2
    u, v = point(t)
    if np.max(abs(u - x)) > 1e-5:
        raise ValueError("unbracketed ray")
    return v


def train(y, err):
    out = []
    for p, i in MODELS:
        for lt in (False, True):
            for dist in (7.0, 6.3):
                for h in (-1, 1):
                    args = (p, i, h, lt, dist)

                    def residual(q):
                        return (beam(centers, *q, *args) - y) / np.hypot(err, 3.0)

                    fits = [
                        least_squares(
                            residual,
                            [308, z],
                            bounds=([295, -4 * np.pi], [321, 4 * np.pi]),
                            diff_step=1e-6,
                        )
                        for z in np.arange(0, 2 * np.pi, np.pi / 3)
                    ]
                    b = min(fits, key=lambda b: b.cost)
                    out.append(
                        [
                            b.x[0],
                            b.x[1] % (2 * np.pi),
                            p,
                            i,
                            h,
                            int(lt),
                            dist,
                            2 * b.cost,
                        ]
                    )
    return np.array(out)


def shift(par, years):
    return beam(centers, *par[:7], dt=years) - beam(centers, *par[:7])


def fit_early(samples):
    from profiles import ridge, strip, stack

    n, e = strip(*stack(samples))
    y, err = ridge(n, e)
    return train(y, err)
