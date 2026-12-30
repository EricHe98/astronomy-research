"""Retrospective tests of signed calibration offsets and per-CCD weighting."""

import numpy as np
import pandas as pd
from audit import (
    ROOT,
    TARGET,
    sample,
    stat,
    load,
    select,
    plate,
    model,
    errors,
    ls,
    groups,
    fit,
    sky,
    clean,
)


def export():
    from obtain import data, vector, write, TARGET

    d = data([TARGET])
    rows = []
    for r in d.itertuples():
        use = np.array(
            [
                v.strip().lower() == "true"
                for v in r.used_by_agis_al.strip("()").split(",")
            ]
        )
        for j in np.where(use)[0]:
            if j > 0:
                rows.append(
                    (
                        r.transit_id,
                        j,
                        vector(r.centroid_pos_al)[j],
                        vector(r.centroid_pos_error_al)[j],
                        vector(r.colour_factor_al)[j],
                    )
                )
    write(pd.DataFrame(rows, columns="transit_id ccd y sigma factor".split()), "af")


def ccd():
    d = select(sample(), TARGET, "agis_al")
    raw = load("af")
    a = raw.merge(d, on="transit_id", validate="many_to_one")
    y = a.y.values
    w = a.sigma.values**-2
    # Within a scan the star is effectively stationary. Remove each scan's own position.
    scan = pd.get_dummies(a.transit_id, dtype=float).values

    def center(q):
        return q - scan @ ((scan.T @ (w * q)) / (scan.T @ w))

    u = center(a.factor.values)
    v = center(y)
    a["group"] = groups(d)[np.searchsorted(d.mjd.values, a.mjd.values)]

    def estimate(cols):
        x = cols.T @ (w[:, None] * cols)
        beta = ls(x, cols.T @ (w * v))
        return beta

    slope = estimate(u[:, None])[0]
    h = w * u * v
    b = w * u * u
    leave = (h.sum() - np.bincount(a.group, weights=h)) / (
        b.sum() - np.bincount(a.group, weights=b)
    )
    # Also solve for the colour effect after arbitrary CCD zero points.
    basis = pd.get_dummies(a.ccd, dtype=float).values[:, 1:]
    adj = estimate(np.c_[u, np.stack([center(k) for k in basis.T], axis=1)])[0]
    return d, a, w, (slope, np.std(leave) * np.sqrt(len(leave) - 1), adj)


def offsets(a):
    x = plate(a)
    w = 1 / errors(a)
    C = np.c_[np.ones(len(a)), a.color]
    X = np.c_[x, C, model(a)] * w[:, None]
    b = ls(X, w * a.al.values)
    resid = w * a.al.values - X @ b
    e = np.sqrt(np.diag(np.linalg.inv(X.T @ X))) * max(
        1, np.linalg.norm(resid) / np.sqrt(len(a) - 8)
    )
    return [b[5], b[6], e[5], e[6]]


def field_offsets():
    return np.array(
        [offsets(select(a)) for _, a in load("controls").groupby("source_id")]
    )


def evaluate():
    d, a, w, values = ccd()
    idx = field_offsets()
    # Convert to inverse-variance transit averages. Apply a visit floor once per crossing.
    out = []
    for k in (0, values[0], values[2]):
        b = (
            a.assign(val=w * (a.y - k * a.factor), weight=w)
            .groupby("transit_id")[["val", "weight"]]
            .sum()
        )
        b = b.loc[d.transit_id]
        y = (b.val / b.weight).values
        err = np.hypot(0.10, 1 / np.sqrt(b.weight.values))
        x = plate(d)
        for off in (False, True):
            M = np.c_[x, np.ones(len(d))] if off else x
            res = stat(d, design=M, y=y, err=err)
            out.append(dict(correction=k, offset=off, **res))
    return pd.DataFrame(out), idx, values


def stressful():
    # Independent implementation for AGIS-used CCDs. A per-visit common error
    # is added after averaging rather than pretending nine CCDs are nine visits.
    d, a, w, _ = ccd()
    b = (
        a.assign(val=w * a.y, weight=w, col=w * a.factor)
        .groupby("transit_id")[["val", "weight", "col"]]
        .sum()
        .loc[d.transit_id]
    )
    y = (b.val / b.weight).values
    col = (b.col / b.weight).values
    err = np.hypot(0.10, 1 / np.sqrt(b.weight.values))
    ang = np.deg2rad(d.angle.values)
    c = np.c_[
        np.ones(len(d)),
        np.sin(2 * ang),
        np.cos(2 * ang),
        np.sin(3 * ang),
        np.cos(3 * ang),
    ]
    variants = [
        ("plain", plate(d)),
        ("color", np.c_[plate(d), col]),
        ("constant+color", np.c_[plate(d), c[:, 0], col]),
        ("scan", np.c_[plate(d), c]),
        ("scan+color", np.c_[plate(d), c, col]),
    ]
    return pd.DataFrame(
        [dict(variant=k, **stat(d, design=x, y=y, err=err)) for k, x in variants]
    )
