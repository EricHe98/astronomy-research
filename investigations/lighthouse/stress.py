"""Post-forecast tests of the ridge measurement, alignment and pattern speeds."""

import numpy as np
from beam import beam, C
from tests import (
    assess,
    apex,
    offset,
    brightness,
    statistic,
    centers,
    ANGLE,
    Y,
    strip,
    stack,
    project,
    ridge,
    smooth,
)


def rolls(a, b, pars):
    # Empirical nulls. The star's own projected motion is negligible inside an era.
    return assess(a, b, pars, N=128)["d"]


def variants(s, old, new, pars):
    def score(d, pred=None, err=None, valid=None, **opts):
        cost = statistic(
            d,
            s["pred"] if pred is None else pred,
            s["err"] if err is None else err,
            s["valid"] if valid is None else valid,
            **opts
        )
        return cost[1:].min() - cost[0]

    rows = {}
    for key, kw in [
        ("unmasked", dict(rad=0)),
        ("wide mask", dict(rad=1.5)),
        ("1-3 keV", dict(energy=0)),
        ("3-7 keV", dict(energy=1)),
        ("narrow", dict(width=1.5, extent=36)),
        ("wide", dict(width=4, extent=48)),
    ]:
        q = assess(old, new, pars, N=256, **kw)
        rows[key] = (
            q["d"],
            score(q["d"], err=q["err"], valid=q["valid"]),
            q["valid"].sum(),
        )
    d = s["d"]

    def add(name, z, **opts):
        rows[name] = (z, score(z, **opts), opts.get("valid", s["valid"]).sum())

    add("peak", np.diff(apex(s["n"], s["e"]), axis=0)[0])
    e = s["e"]
    keep = e.min(axis=0) > 0.80
    add("chip cut", offset(*np.where(keep, brightness(s["n"], e), 0.0)))
    add("twice floors", d, common=2.0, floor=4.0)
    du, dv = project(np.array([-0.025, -0.021])) * s["dt"]
    y = apex(s["n"][0], e[0])
    add("sky", d + dv - du * np.gradient(y, centers))
    for i in range(7):
        add("drop " + str(centers[i]), d, valid=(np.arange(7) != i))
    # Free frame translation, then an arbitrary rotation (much larger than aspect errors).
    for k in (1, 2):
        X = np.array([np.ones(7), centers - 195.0])[:k].T
        z = (d - s["pred"]).T
        A = X / np.hypot(s["err"], 2.0)[:, None]
        z = z / np.hypot(s["err"], 2.0)[:, None]
        cost = ((z - A @ np.linalg.lstsq(A, z, rcond=None)[0]) ** 2).sum(axis=0)
        rows[["free translation", "free tilt"][k - 1]] = (
            d,
            cost[1:].min() - cost[0],
            7,
        )
    return rows


def survey(s, pars):
    # Give each prescription its whole early fit basin, both handednesses.
    # For each PA and phase solve at fixed projected position before and after.
    # If u = speed*t*f(arg), du/dt can vanish first at
    # |u| = speed*f^2*P/(2pi*|df/darg|). Check this on the grid.
    y, err = ridge(s["n"][0], s["e"][0])
    axes = np.arange(295, 321.01, 0.25)[:, None]
    g = np.linspace(-np.pi, np.pi, 2001)
    phase = np.deg2rad(np.arange(0.0, 360.0, 2.0))
    out = []
    for pa, phi, p, i, hand, delay, distance, cost in pars:
        theta, inc, cone = map(np.deg2rad, (axes - ANGLE, i, 4.5))
        x = np.sin(inc) * np.cos(cone) + np.cos(inc) * np.sin(cone) * np.cos(g)
        z = np.cos(inc) * np.cos(cone) - np.sin(inc) * np.sin(cone) * np.cos(g)
        f = (np.cos(theta) * x - np.sin(theta) * np.sin(cone) * np.sin(g)) / (
            1 - 0.8 * delay * z
        )
        minfold = np.min(
            C
            * 0.8
            * 206264.806
            / (distance * 1000)
            * f**2
            * p
            / (2 * np.pi * np.maximum(abs(np.gradient(f, g, axis=1)), 1e-10))
        )
        assert minfold > 300
        args = p, i, hand, delay, distance
        early = beam(centers, axes[..., None], phase[:, None], *args)
        fit = (((early - y) / np.hypot(err, 3.0)) ** 2).sum(axis=-1)
        ip, jp = np.where(fit <= min(cost, fit.min()) + 6)
        late = beam(centers, axes[ip], phase[jp, None], *args, dt=s["dt"])
        alt = statistic(s["d"], late - early[ip, jp], s["err"], s["valid"])
        out.append([fit.min(), minfold, len(ip), alt.min() - s["scores"][0]])
    return np.asarray(out)


def fraction(s):
    # Per strip fit the orientation of each late *profile* in data space.
    # Free constant + normalization. Profile residuals are descriptive because
    # smoothing and common early noise correlate all mixture hypotheses.
    early, late = smooth(brightness(s["n"], s["e"]), 3.0, axis=-1)

    def norm(q):
        q = q[..., abs(Y) < 60]
        q = q - q.mean(axis=-1, keepdims=True)
        return q / np.linalg.norm(q, axis=-1, keepdims=True)

    target = norm(late)
    grid = np.linspace(0, 1, 21)
    scores = []
    for delta in s["pred"][1:]:
        # Only move the central excess. Avoid transporting noise from the wings.
        base = early.copy()
        base[:, abs(Y) > 50] = 0.0
        moved = np.array(
            [np.interp(Y - d, Y, a, left=0.0, right=0.0) for d, a in zip(delta, base)]
        )
        model = early[None] + grid[:, None, None] * (moved - base)
        dot = np.maximum(0.0, (norm(model) * target).sum(axis=-1))
        scores.append((1.0 - dot**2).mean(axis=-1))
    return grid, np.array(scores)


def rotation(s):
    # Intercept at pulsar and slope of the most favorable free linear distortion.
    x = np.stack([np.ones(7), centers], axis=1)
    w = np.hypot(s["err"], 2.0)[:, None]
    z = (s["d"] - s["pred"]).T / w
    a = x / w
    pars = np.linalg.lstsq(a, z, rcond=None)[0]
    j = 1 + np.argmin(((z - a @ pars) ** 2).sum(axis=0)[1:])
    return pars[0, j], np.rad2deg(np.arctan(pars[1, j]))


def amplitude(s, floor):
    # Common factor on the predicted displacement. No conversion to bulk speed.
    v = s["pred"][1:, :, None]
    w = np.linalg.inv(np.diag(s["err"] ** 2 + floor**2) + (floor / 2) ** 2)
    wt = v.transpose(0, 2, 1) @ w
    var = 1 / (wt @ v).ravel()
    return (wt @ s["d"]).ravel() * var, np.sqrt(var)


def timing(old, new, pars, s):
    t0 = np.average([o["meta"][1] for o in old], weights=[o["meta"][2] for o in old])

    def mean(group):
        times = [(o["meta"][1] - t0) / 365.25 for o in group]
        w = [o["meta"][2] for o in group]
        return np.array(
            [
                np.average(
                    [beam(centers, *q[:7], dt=t) for t in times], axis=0, weights=w
                )
                for q in pars
            ]
        )

    return np.max(abs(mean(new) - mean(old) - s["pred"][1:]))
