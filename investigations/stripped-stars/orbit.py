"""Absolute along-scan astrometry given a resolved orbit. Angles north through east."""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
# source ID, P, T (HJD - 2400000), e, a (mas), i, node, periastron
# The relative orientation (including the sign) is fixed from the resolved images.
O = {
    "HD 9939": (
        "292069737612587648",
        25.208958,
        51786.908,
        0.10166,
        1,
        61.56,
        262.29,
        313.07,
    ),
    "phi Per": ("405987526029851264", 126.6982, 56110.03, 0, 5.89, 77.6, -64.3, 0),
    "28 Cyg": ("2059262344012317312", 359.26, 59524.8, 0, 7.426, 118.7, 146, 90),
    "V2119 Cyg": ("2057982375009189632", 63.1475, 59526, 0, 1.809, 49.5, 116.2, 90),
    "60 Cyg": (
        "2163533670229171968",
        147.617,
        59598.5,
        0.20,
        3.032,
        84.6,
        196.8,
        152.4,
    ),
    "HR 2142": ("3018473985947646208", 80.8733, 59541.3, 0, 1.914, 77.7, 210.4, 270),
    "HD 161306": ("4164870026493734400", 99.315, 59759.0, 0, 1.764, 34.0, 48.1, 270),
    "7 Vul": ("2017735817073815680", 69.5258, 59847.6, 0, 2.005, 98.7, 151, 270),
}
TARGET = "28 Cyg"


def load(k):
    return pd.read_csv(
        ROOT / (k + ".csv.gz"), dtype={"source_id": str, "transit_id": str}
    )


def select(d, name=None, mode="al"):
    if name:
        d = d[d.source_id == O[name][0]]
    k = dict(al="n", agis_al="agis", all_al="finite")[mode]
    v = d.loc[(d[k] >= 3) & d[mode].notna()].copy()
    v["al"] = v[mode]
    return v.sort_values("mjd").reset_index(drop=True)


def plane(t, p, T, e, a, i, node, w):
    m = 2 * np.pi * (t + 0.5 - T) / p
    E = m.copy()
    for _ in range(9):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    i, node, w = np.deg2rad([i, node, w])
    x = np.cos(E) - e
    y = np.sqrt(1 - e**2) * np.sin(E)
    l = x * np.cos(w) - y * np.sin(w)
    h = (x * np.sin(w) + y * np.cos(w)) * np.cos(i)
    return np.stack(
        [l * np.sin(node) + h * np.cos(node), l * np.cos(node) - h * np.sin(node)],
        axis=-1,
    )


def sky(d):
    a = np.deg2rad(d.angle.to_numpy())
    return np.c_[np.sin(a), np.cos(a)]


def plate(d):
    s = sky(d)
    return np.c_[s, s * ((d.mjd.to_numpy() - 57800) / 365.25)[:, None], d.par]


def model(d, name=TARGET, els=None):
    # HD 9939 is tabulated directly in the primary's convention.
    z = plane(d.mjd.to_numpy(), *(O[name][1:] if els is None else els))
    return np.sum(sky(d) * z, axis=1) * (1 if name == "HD 9939" else -1)


def groups(d, gap=4):
    return np.cumsum(np.r_[0, np.diff(d.mjd.to_numpy()) > gap])


def errors(d, floor=0.10):
    return np.hypot(floor, d.err.values)


def ls(X, y):
    return np.linalg.lstsq(X, y, rcond=1.0e-11)[0]


def clean(X, y):
    return y - X @ ls(X, y)


def fit(d, name=TARGET, design=None, z=None, err=None, y=None):
    if err is None:
        err = errors(d)
    if y is None:
        y = d.al.values
    if z is None:
        z = model(d, name)
    if design is None:
        design = plate(d)
    w = 1 / err
    a = w[:, None] * design
    b = w * y
    v = w * z
    reg = ls(a, b)
    baseline = b - a @ reg
    k = ls(a, v)
    o = v - a @ k
    den = np.linalg.norm(o)
    alpha = o @ baseline / den**2
    delta = alpha * k[4]
    r = baseline - alpha * o
    return dict(
        n=len(d),
        par0=reg[4],
        par=reg[4] - delta,
        bias=delta,
        axis=alpha,
        formal=1 / den,
        formal_score=alpha * den,
        chi0=baseline @ baseline,
        chi=r @ r,
        rms=np.sqrt(np.mean((r / w) ** 2)),
        mederr=np.median(err),
        atten=den / np.linalg.norm(v),
        tilt=k[4],
    )


def period(d):
    # Circular orbit with arbitrary orientation. Grid fixed by resolution.
    w = 1 / errors(d)
    a = plate(d) * w[:, None]
    r = clean(a, d.al.values * w)
    u = sky(d) * w[:, None]
    t = d.mjd.to_numpy()
    freq = np.linspace(1 / 500, 1 / 15, 6001)
    gain = []
    for f in freq:
        p = 2 * np.pi * f * t
        z = clean(a, np.c_[u * np.cos(p[:, None]), u * np.sin(p[:, None])])
        gain.append(np.linalg.norm(z @ ls(z, r)) ** 2)
    return 1 / freq, np.array(gain)


def bench():
    d = load("bench")
    for name in list(O)[:2]:
        a = select(d, name)
        print(name, len(a), len(np.unique(groups(a))), fit(a, name), flush=True)
        p, z = period(a)
        idx = np.argmax(z)
        ref = np.argmin(abs(1 / p - 1 / O[name][1]))
        print(
            "peak",
            p[idx],
            z[idx],
            "expected",
            p[ref],
            z[ref],
            "grid points better",
            np.sum(z > z[ref]),
            flush=True,
        )


if __name__ == "__main__":
    bench()
