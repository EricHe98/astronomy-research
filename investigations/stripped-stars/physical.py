"""Translate the signed sky motion to total mass, velocities and light-dependent splits."""

from audit import (
    ROOT,
    TARGET,
    O,
    model,
    plate,
    stat,
    errors,
    ls,
    fit,
    sample,
    select,
    groups,
)
from orbit import plane, sky
from detector import field_offsets
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

P, T, e, A, I, N, W = O[TARGET][1:]


def numbers(par, axis, beta, a=A, p=P, inc=I):
    au = a / par
    mt = au**3 / (p / 365.25) ** 2
    B = axis / a + beta + np.zeros_like(au)
    kv = 2 * np.pi * 149597870.7 * au * np.sin(np.deg2rad(inc)) / (p * 86400)
    return np.array(
        [
            1000 / par,
            3261.56 / par,
            au,
            mt,
            B,
            B / (1 - B),
            mt * (1 - B),
            mt * B,
            kv * B,
            kv * (1 - B),
        ]
    )


def zero():
    d = pd.read_csv(ROOT / "gaia.csv", dtype={"source_id": str})
    return -float(
        d.loc[
            (d.source_id == O[TARGET][0]) & (d.table == "gaia_source"),
            "tentative_parallax_bias",
        ].item()
    )


def corrected():
    d = select(sample(), TARGET)
    R = np.c_[np.ones(len(d)), d.color]
    d.al -= R @ np.median(field_offsets()[:, :2], axis=0)
    return d


def resolved_fits():
    """Fit resolved positions alone, equal total weight on each CHARA night."""
    d = pd.read_csv(ROOT / "chara.csv").query("star==@TARGET")
    t = d.hjd.values
    ang = np.deg2rad(d.pa.values)
    z = d.rho.values[:, None] * np.c_[np.sin(ang), np.cos(ang)]
    days = np.floor(t)
    weight = 1 / np.sqrt(np.sum(days[:, None] == days, axis=1))

    def run(mask):
        def res(x):
            p, u, a, i, no = x
            pred = a * plane(t - 0.5, p, u, 0, a, i, no, 90)
            return ((pred - z) * weight[:, None])[mask].ravel()

        sol = least_squares(
            res, [P, T, A, I, N], x_scale="jac", ftol=1.0e-12, xtol=1.0e-12
        )
        assert sol.success
        return sol.x

    return np.array([run(days != j) for j in [-1, *np.unique(days)]])


def ellipse(d):
    # Independently refit the resolved orbit leaving a whole night out, then
    # propagate its correlated period/epoch/axis/angle shifts back to Gaia.
    raw = resolved_fits()
    out = []
    for p, u, a, i, no in raw:
        z = model(d, els=(p, u, 0, a, i, no, 90))
        s = fit(d, z=z)
        out.append(
            [
                s["axis"],
                s["par"],
                s["bias"],
                numbers(s["par"], s["axis"], 0.01, a, p, i)[3],
            ]
        )
    return np.column_stack([raw, np.array(out)])


def jack(q):
    return np.std(q, axis=0) * np.sqrt(len(q) - 1)


def budget(d, zp=0):
    # Directly propagate paired parallax and fitted axis through nonlinear functions.
    def save(s):
        return np.r_[
            s["axis"], s["par"], s["bias"], numbers(s["par"] + zp, s["axis"], 0.01)
        ]

    q = save(fit(d))
    groupsets = [groups(d), np.floor((d.mjd.values - 56800) / 365.25)]
    samples = []
    for g in groupsets:
        samples.append(jack(np.array([save(fit(d.loc[g != i])) for i in np.unique(g)])))
    return np.vstack([q, *samples])


def annual(d):
    # Vary the node keeping the real times, period and inclination. Fraction
    # of the orbital vector aligned with parallax AFTER projecting out the motion.
    w = 1 / errors(d)
    from orbit import clean

    X = w[:, None] * plate(d)
    p = clean(X[:, :4], X[:, 4])
    out = []
    for no in np.arange(360):
        z = w * model(d, els=(P, T, e, A, I, no, W))
        x = clean(X[:, :4], z)
        corr = x @ p / np.linalg.norm(p) / np.linalg.norm(x)
        out.append([no, x @ p / (p @ p), corr])
    return np.array(out)


def from_speed(d, k, dk, geom):
    """Infer mass and optical fractions without adopting either a mass or a flux ratio.

    k and dk come from a separate velocity series. Leave the optical fraction
    unconstrained so no boundary artificially narrows the uncertainty.
    """

    def combine(p, i, a, x, par, speed=k):
        vals = numbers(par + zero(), x, 0, a, p, i)
        fraction = speed / (vals[8] + vals[9])
        return np.array([fraction, fraction - x / a, fraction * vals[3]])

    def estimate(v):
        s = fit(v)
        return combine(P, I, A, s["axis"], s["par"])

    full = fit(d)
    x = full["axis"]
    y = full["par"]
    baseline = combine(P, I, A, x, y)
    group = groups(d)
    year = np.floor((d.mjd.to_numpy() - 56800) / 365.25)
    ast = np.maximum.reduce(
        [
            jack(np.array([estimate(d.loc[g != j]) for j in np.unique(g)]))
            for g in (group, year)
        ]
    )
    # Retain the covariance between the resolved orbit and the Gaia projection.
    sky = jack(
        np.array(
            [combine(p, i, a, axis, par) for p, _, a, i, _, axis, par, *_ in geom[1:]]
        )
    )
    spectra = combine(P, I, A, x, y, k + dk) - baseline
    return baseline, np.sqrt(ast**2 + sky**2 + spectra**2)
