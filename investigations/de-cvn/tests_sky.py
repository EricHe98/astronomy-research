"""Companion tests with shared astrometric nuisance fits."""

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution
from sky import (
    Plate,
    visits,
    phase,
    planet,
    orient,
    K,
    PHI,
    YEARS,
    LIGHT,
    CUT,
    YR,
    inject,
    project,
    size,
    regress,
    xy,
)


def scene(d, twice=False, **kw):
    s = Plate(d, **kw)
    if twice:
        s = Plate(d, floor=max(0.2, 2 * s.scatter), **kw)
    return s


def boxes(s, nsig=1, phase_free=False, fixed_k=False):
    # Optimize over the whole box, including period/phase combinations
    # that may have been ruled out by the unpublished timing covariance.
    t = (s.d.time.to_numpy() - CUT) / YR
    n = nsig
    low_k = K if fixed_k else K - 5.01 * n
    high_k = K if fixed_k else K + 5.01 * n
    limits = [
        (YEARS - 0.36 * n, YEARS + 0.36 * n),
        (0, 360) if phase_free else (PHI - 12.5 * n, PHI + 12.5 * n),
        (0, 2 * np.pi),
        (-0.999, 0.999),
        (low_k, high_k),
    ]

    def objective(p):
        years, phi, node, ci, k = p
        v = s.remove(planet(s.d, years, phi)) @ orient(node, ci) * s.plx / LIGHT * k
        return v @ v - 2 * v @ s.v

    a = differential_evolution(objective, limits, seed=11998, tol=1e-7, popsize=11)
    years, phi, node, ci, k = a.x
    result = s.constrained(years, phi, k)
    if result[0] > a.fun + 0.001:
        raise ValueError("angle check")
    return [*result, years, phi, k]


def alternatives(d):
    a = d.loc[d.agis >= 3].copy()
    a["al"] = a.agis_al
    t = np.deg2rad(d.angle.to_numpy())
    seasons = np.floor((d.time - CUT) * 2 / YR).astype(int)
    z = np.c_[
        np.sin(2 * t),
        np.cos(2 * t),
        np.sin(3 * t),
        np.cos(3 * t),
        np.nan_to_num(d.color),
        pd.get_dummies(d.gate, dtype=float),
        pd.get_dummies(d.window, dtype=float),
        np.nan_to_num(d.mag),
    ]
    out = {
        "primary": Plate(d),
        "double": scene(d, True),
        "no inner": Plate(d, binary=False),
        "angle+color+gates": Plate(d, nuisance=z),
        "AGIS": Plate(a),
        "outside eclipse": Plate(d[abs(phase(d)) > 0.05]),
        "unblended": Plate(d.loc[d.blend == 0]),
    }
    for k in np.unique(seasons):
        out[f"omit {k}"] = Plate(d[seasons != k])
    return out


def stress(d):
    def row(s):
        delta, b, c = s.constrained()
        return [
            len(s.d),
            s.scatter,
            s.plx,
            s.cost,
            *s.free()[:2],
            delta,
            np.degrees(b),
            np.degrees(np.arccos(c)),
        ]

    return pd.DataFrame(
        {k: row(s) for k, s in alternatives(d).items()},
        index="n floor_MAD parallax null gain axis delta node inc".split(),
    ).T


def false_exclusion(s, n=4096):
    # Block sign changes on standardized residuals. Re-fit the nuisance space
    # after flipping the residuals, using the observed weights throughout.
    rng = np.random.default_rng(10288)
    out = []
    for j, g in enumerate((s.g, np.floor((s.d.time - CUT) * 2 / YR))):
        u, g = np.unique(g, return_inverse=True)
        noise = project(
            s.q, s.v[:, None] * rng.choice([-1.0, 1.0], size=(len(u), n))[g]
        )
        gain, miss = inject(s, s.plx, n, rng, noise=noise)
        y, b, c = s.constrained()
        z = s.remove(planet(s.d)) * s.plx / LIGHT * K
        unit = z @ orient(b, c)
        loss = -unit @ unit - 2 * unit @ noise
        out.append(
            [
                len(u),
                n,
                (gain >= 25).sum(),
                (miss >= y).sum(),
                miss.max(),
                (loss >= y).sum(),
                loss.max(),
            ]
        )
    return np.array(out)
