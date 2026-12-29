"""Gaia scan projections of Jacobi orbits. East, north in mas. Times MJD TDB."""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
BENCH = "594989417312890368"
HOST = "6843672087120107264"
CUT = 57905.0
MJ = 1 / 1047.3486
YR = 365.25
REF = 59000.0
# a (au), e, i, omega, Omega (deg), tau, P (yr), masses B,c in Jupiter units
K26 = (
    [10.75, 0.069, 142, 102, 63.8, 0.133, 30.5],
    [3.74, 0.283, 142.5, 27, 65.4, 0.694, 6.28],
    19.5,
    11.1,
    1.31,
    24.5252,
)
H23 = (
    [9.6, 0.14, 146.8, 183, 73.5, 0.308, 25.6],
    [3.53, 0.41, 150.9, 46, 89.1, 0.687, 5.74],
    28.0,
    12.7,
    1.32,
    24.5276,
)


def load(name):
    return pd.read_csv(
        ROOT / (name + ".csv.gz"), dtype={"source_id": str, "transit_id": str}
    )


def visits(d):
    return d[d.n >= 3].sort_values("mjd").reset_index(drop=True)


def relative(t, a, e, i, w, o, f, T, ref=REF):
    m = 2 * np.pi * ((np.asarray(t) - ref) / YR / T - f)
    E = m.copy()
    for _ in range(12):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    x, y = (np.cos(E) - e), np.sqrt(1 - e**2) * np.sin(E)
    i, w, o = np.deg2rad([i, w, o])
    l, h = x * np.cos(w) - y * np.sin(w), (x * np.sin(w) + y * np.cos(w)) * np.cos(i)
    return a * np.column_stack(
        (l * np.sin(o) + h * np.cos(o), l * np.cos(o) - h * np.sin(o))
    )


def tracks(t, model=K26):
    b, c, mb, mc, m, px = model
    return -px * mb * MJ / (m + (mb + mc) * MJ) * relative(t, *b), -px * mc * MJ / (
        m + mc * MJ
    ) * relative(t, *c)


def unit(d):
    a = np.deg2rad(d.angle.to_numpy())
    return np.column_stack((np.sin(a), np.cos(a)))


def designs(d, model=K26):
    u = unit(d)
    return np.column_stack([(x * u).sum(axis=1) for x in tracks(d.mjd, model)])


def plate(d):
    u = unit(d)
    return np.c_[u, u * ((d.mjd.to_numpy() - CUT) / YR)[:, None], d.par]


def accel(d):
    return 0.5 * unit(d) * ((d.mjd.to_numpy() - CUT) / YR)[:, None] ** 2


def fit(x, y):
    return np.linalg.lstsq(x, y, rcond=1.0e-11)[0]


def remove(x, y):
    return y - x @ fit(x, y)


def rss(y):
    return float(y @ y)


def scale(y):
    return 1.4826 * np.median(np.abs(y - np.median(y)))


def bend(d):
    # Free quadratic in the two sky coordinates, no ephemeris.
    x = plate(d)
    y = d.al.to_numpy()
    a = accel(d)
    p = fit(np.c_[x, a], y)
    return p[-2:], rss(remove(x, y)) - rss(remove(np.c_[x, a], y))


def validate_reference(d):
    u = unit(d)
    orbit = [
        6.487,
        0.497,
        *np.rad2deg([1.102, 4.343, 6.190]),
        0,
        (6.487**3 / 1.052) ** 0.5,
        51544.5 + 28.164 * YR,
    ]

    def xy(t):
        return 38.798 * relative(t, *orbit)

    assert (
        np.max(abs(xy([59219.24, 59604.22]) - [[155.64, 100.24], [159.67, 37.78]]))
        < 0.8
    )
    s = -(u * xy(d.mjd)).sum(axis=1) * 0.067 / 1.052
    ref = fit(np.c_[plate(d), accel(d)], s)[-2:]
    x = plate(d)
    y = d.al.to_numpy()
    beta = fit(np.c_[x, s], y)
    return ref, beta[-1], scale(remove(np.c_[x, s], y)), beta[4]


def assess(d, y, floor, model=K26):
    x = plate(d)
    bc = designs(d, model)
    xb = np.c_[x, bc[:, 0]]
    z = remove(xb, bc[:, 1])
    r = remove(xb, y)
    k = z @ r / (z @ z)
    return np.array(
        [(2 * (r @ z) - z @ z) / floor**2, k, rss(r) / floor**2, rss(r - z) / floor**2]
    )


def predict(d, y, model=K26):
    x = plate(d)
    b, c = designs(d, model).T
    j = d.mjd.to_numpy() < CUT
    m = np.column_stack((y, y - b, y - c, y - b - c))
    return m[~j] - x[~j] @ fit(x[j], m[j])
