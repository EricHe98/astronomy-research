"""Visit-level estimation. Position vectors are east and north in mas."""

import numpy as np
import pandas as pd
from plates import S1, S2, LENS


def visits(d):
    d = d[d.good].copy()
    d["visit"] = d.frame.str[:6]
    g = d.groupby(["source_id", "visit"])
    m = g[
        [
            "mjd",
            "roll",
            "east",
            "north",
            "pe",
            "pn",
            "le",
            "ln",
            "sep",
            "E",
            "N",
            "phot_g_mean_mag",
            "ruwe",
            "parallax",
            "parallax_error",
            "pmra",
            "pmdec",
            "neighbor",
        ]
    ].median()
    m["n"] = g.size()
    return m.reset_index().sort_values("mjd")


def matrix(d):
    n = len(d)
    J = np.tile(np.eye(2), (n, 1))
    t = (d.mjd.to_numpy() - 57936.375) / 365.25
    return np.c_[J, J * np.repeat(t, 2)[:, None], d[["pe", "pn"]].values.ravel()]


def deflection(d, mass):
    dr = d[["E", "N"]].values - d[["le", "ln"]].values
    return (
        0.5
        * dr
        * (np.sqrt(1 + 4 * 8.144 * mass * 767 / np.sum(dr**2, axis=1))[:, None] - 1)
    )


def motion(d, mass=0.12):
    x = matrix(d)
    y = (d[["east", "north"]].values - deflection(d, mass)).ravel()
    b = np.linalg.lstsq(x, y, rcond=None)[0]
    r = (y - x @ b).reshape(-1, 2)
    cov = np.linalg.inv(x.T @ x)
    jk = np.array(
        [
            np.linalg.lstsq(
                np.delete(x, [i, i + 1], axis=0), np.delete(y, [i, i + 1]), rcond=None
            )[0]
            for i in range(0, len(y), 2)
        ]
    )
    return b, r, cov, jk


def calibrators(v):
    rows = []
    for k, g in v.groupby("source_id"):
        if k in (S1, S2, LENS):
            continue
        d = g[(g.sep > 2000) & (g.neighbor > 800)]
        if len(d) < 7 or not (d.ruwe.iloc[0] < 1.4 and d.parallax_error.iloc[0] < 0.65):
            continue
        b, r, cov, jk = motion(d)
        rows.append(
            [
                k,
                len(d),
                d.phot_g_mean_mag.iloc[0],
                d.parallax.iloc[0],
                d.parallax_error.iloc[0],
                b[4],
                b[4] - d.parallax.iloc[0],
                b[2] - d.pmra.iloc[0],
                b[3] - d.pmdec.iloc[0],
                np.sqrt((r * r).sum() / (r.size - 5)),
                np.sqrt(cov[4, 4]),
                np.std(jk[:, 4]) * np.sqrt(len(d) - 1),
            ]
        )
    return pd.DataFrame(
        rows, columns="id n mag gaia se hst dp de dn scatter h j".split()
    )


def bright(raw, a, lens):
    # Compare residuals on each star's own time grid. No parallax assumed for Source 2.
    from plates import short_plates

    short = short_plates(raw)
    v = short.groupby("visit").median(numeric_only=True).sort_values("mjd")
    X = matrix(v)
    y = v[["re", "rn"]].to_numpy().ravel()
    delta = np.linalg.lstsq(X, y, rcond=None)[0]
    v = v.loc[a.visit]
    # Annual motion of the lens relative to Source 2. Transport the short-frame
    # residual to the long-frame time, retaining the DR4 change within the orbit.
    z = (
        a[["east", "north"]].to_numpy()
        - deflection(a, 0.12)
        - v[["re", "rn"]].to_numpy()
    )
    Y = matrix(a)
    beta = np.linalg.lstsq(Y, z.ravel(), rcond=None)[0]
    jk = np.array(
        [
            np.linalg.lstsq(
                np.delete(Y, [i, i + 1], 0),
                np.delete(z.ravel(), [i, i + 1]),
                rcond=None,
            )[0]
            for i in range(0, len(Y), 2)
        ]
    )
    return (
        short,
        delta,
        np.sqrt(((y - X @ delta) ** 2).sum() / (len(y) - 5)),
        lens.parallax - beta[4],
        jk[:, 4].std() * np.sqrt(len(a) - 1),
        np.sqrt(((z.ravel() - Y @ beta) ** 2).sum() / (len(Y) - 5)),
    )


def roll_design(v):
    # A constant detector-frame centroid offset rotated to sky for each visit.
    theta = np.deg2rad(v.roll.to_numpy())
    c, s = np.cos(theta), np.sin(theta)
    R = np.stack([np.column_stack([c, s]), np.column_stack([-s, c])], axis=1).reshape(
        -1, 2
    )
    return np.c_[matrix(v), R]


def roll_fit(v, y):
    X = matrix(v)
    A = roll_design(v)
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    e = y - A @ b
    rms = np.sqrt(e @ e / (len(e) - len(b)))
    jk = np.array(
        [
            np.linalg.lstsq(
                np.delete(A, [i, i + 1], 0), np.delete(y, [i, i + 1]), rcond=None
            )[0]
            for i in range(0, len(y), 2)
        ]
    )
    sig = max(
        np.sqrt(np.linalg.inv(A.T @ A)[4, 4]) * rms,
        jk[:, 4].std() * np.sqrt(len(jk) - 1),
    )
    return (
        b,
        sig,
        rms,
        np.sqrt(np.linalg.inv(A.T @ A)[4, 4] / np.linalg.inv(X.T @ X)[4, 4]),
    )


def repeats(h):
    # Geometry nearly repeats at pairs of visits separated by a year. Free of
    # a static detector offset. Retain the small residual parallax term.
    x = h[["east", "north"]].to_numpy() - deflection(h, 0.12)
    rows = []
    for i, j in zip(*np.triu_indices(len(h), 1)):
        dt = (h.mjd.iloc[j] - h.mjd.iloc[i]) / 365.25
        if abs(dt - 1) > 0.03 or abs(h.roll.iloc[j] - h.roll.iloc[i]) > 0.1:
            continue
        f = h[["pe", "pn"]].values
        rows.append(
            [
                h.visit.iloc[i],
                h.visit.iloc[j],
                *((x[j] - x[i]) / dt),
                np.linalg.norm(f[j] - f[i]),
            ]
        )
    return pd.DataFrame(rows, columns="first second east north pf_change".split())
