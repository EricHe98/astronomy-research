"""Printed forecasts and early-season projections. E is orbital cycle."""

import numpy as np
from timing import DAY, EPH


def clocks(star, e):
    e = np.asarray(e, dtype=float)
    if star == "DE":
        a = -7.18e-5 + 7.88e-8 * e
        b = -6.1e-12 * e**2
        s = 9.67e-5 + 0.000325 * np.sin(
            2 * np.pi * e * EPH["DE"][1] / (11.22 * 365.25) + np.radians(135.55)
        )
        return {
            key: DAY * val
            for key, val in dict(
                Han=a + b + s, decay=a + b, doubled=a + 2 * b + s, fast=a + 2 * b
            ).items()
        }
    x = -4.8e-8 * e
    q = (
        -0.4e-5
        + 5.79e-8 * e
        + 0.635e-12 * e**2
        + 10**-3.78 * np.sin(4.25e-4 * e + 2.95)
    )
    a = 8e-5 + 6.5e-8 * e - 0.6e-12 * e**2 + 10**-3.78 * np.sin(3.16e-4 * e - 3.06)
    b = (
        17e-5
        + 3.9e-8 * e
        + 10**-3.86 * np.sin(3.5e-4 * e + 2.9)
        + 10**-3.63 * np.sin(1.4e-4 * e - 0.7)
    )
    return dict(
        Qian=DAY * (q + x),
        one=DAY * (a + x),
        two=DAY * (b + x),
        Pulley=DAY * (0.0002 - 1.1e-13 * e**2),
    )


SEASONS = {
    "DE": [["DE16"], ["DE22", "DE23"], ["DE49"]],
    "RR": [["RR3", "RR4", "RR5"], ["RR30", "RR32"]],
}


def seasons(star, r):
    return np.array(
        [
            [
                np.mean([r[k]["epoch"] for k in group]),
                np.mean([r[k]["time"] for k in group]),
                max(r[k]["err"] for k in group),
            ]
            for group in SEASONS[star]
        ]
    ).T


def project(star, r, ep):
    e, y, err = seasons(star, r)
    models = {"linear": np.zeros_like(e), **clocks(star, e)}
    test = {"linear": np.zeros_like(ep), **clocks(star, ep)}
    B = np.stack([np.ones_like(e), e - e[0]], axis=-1)
    F = np.stack([np.ones_like(ep), ep - e[0]], axis=-1)
    cov = np.linalg.inv((B.T / err**2) @ B)
    co = cov @ (B.T / err**2)
    se = np.sqrt(((F @ cov) * F).sum(axis=-1))
    pred = {k: test[k] + F @ co @ (y - m) for k, m in models.items()}
    return pred, se, co @ y, np.diag(cov) ** 0.5


if __name__ == "__main__":
    from obtain import TRAIN, normalized as read
    from timing import reference, batch

    d = {k: read(k) for k in TRAIN}
    r = batch(d, TRAIN, reference(d, TRAIN))
    for star, mjd in [("DE", 60381), ("RR", 60960), ("RR", 61016)]:
        t, p = EPH[star]
        ep = np.round((mjd - 56999.5 - t) / p)
        v, se, b, s = project(star, r, ep)
        print(
            star,
            ep,
            "printed",
            {k: float(np.round(x, 2)) for k, x in clocks(star, ep).items()},
            "forecast",
            {k: float(np.round(x, 2)) for k, x in v.items()},
            "error",
            round(float(se), 2),
            "fit",
            b,
            s,
        )
