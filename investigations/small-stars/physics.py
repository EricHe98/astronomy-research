"""From velocities to mass, size and light changes. Speeds in km/s."""

from itertools import product
import numpy as np
from shape import P
from orbit import projected
from obtain import stars
from lines import TARGET


def physical(a, b, cosi=0.027, r=0.10843, k=0.34929):
    s = stars().loc[TARGET]
    e2 = s.esw**2 + s.ecw**2
    q = a / b
    fac = 1.036149e-7 * P * (1 - e2) ** 1.5
    m = fac * (a + b) ** 2 / (1 - cosi**2) ** 1.5
    sep = (a + b) * P * 86400 / (2 * np.pi * 695700) * np.sqrt((1 - e2) / (1 - cosi**2))
    return np.array([q, fac * a**3, m * b, m * a, sep, r * sep, r * k * sep])


def old():
    # VizieR J/AJ/158/106/table4, KIC 6449358, Time and RV1. Constant zero fitted freely.
    t = [
        6557.73275,
        6559.72268,
        6584.63158,
        6585.63008,
        6757.89224,
        6760.90501,
        6761.87212,
        6763.88043,
        6784.82126,
        6787.80865,
        6815.78483,
        6816.76558,
        6818.76389,
        6819.76152,
    ]
    y = np.array(
        [
            47.972,
            116.332,
            44.828,
            20.64,
            46.407,
            96.766,
            116.275,
            36.021,
            115.987,
            20.638,
            40.477,
            21.538,
            101.418,
            114.484,
        ]
    )
    u = projected(2450000 + np.array(t), stars().loc[TARGET])
    a = np.c_[np.ones(len(t)), u]
    g, k = np.linalg.lstsq(a, y, rcond=None)[0]
    print(
        "Table 4 zero, speed, RMS, f, expected speed at printed f",
        g,
        k,
        np.std(y - g - k * u),
        physical(k, 112)[1],
        (0.126 / physical(1, 112)[1]) ** (1 / 3),
    )
    return k


def tides(a, b, r, k, third, u, y):
    q = a / b
    f = 0.01072

    def amp(z, x, U, Y):
        return 0.15 * (15 + U) / (3 - U) * (
            1 + Y
        ) * z * x**3, 5 / 16 * z * x**4 * 2.5 * U / (3 - U) * (2 + Y)

    A, B = amp(q, r, u, y)
    C, D = amp(1 / q, r * k, 0.7, 0.4)
    return np.array([-(1 - third - f) * A - f * C, -(1 - third - f) * B + f * D]) * 1e6


def calc(a, b, colour):
    print("q, f, masses, axis and radii", physical(a, b))
    out = np.array(
        [
            physical(i, j, r * z, r, k)
            for i, j, (r, k, z) in product(
                [47, 49],
                [109, 115],
                [(0.11167, 0.32856, 0.34749), (0.10635, 0.36361, 0.15312)],
            )
        ]
    )
    print("Sensitivity", out.min(0), out.max(0))
    print("Gaia uncorrected", physical(44.57, b))
    old()
    f = 0.01072
    ph = colour
    for t in [6200, 6600, 7000, 7400]:
        _, K, T, alpha, _ = ph[ph[:, 0] == t][0]
        btemp = np.interp(0.1005 * K, ph[:, 1], ph[:, 0])
        red = np.interp(btemp, ph[:, 0], ph[:, 2]) / T
        beta = np.interp(btemp, ph[:, 0], ph[:, 3])
        beam = (
            lambda third: (alpha * a * (1 - third - f) - beta * b * f)
            * 1e6
            / 299792.458
        )
        print(
            "primary, B temperature, red depth ratio, beaming at 0,13,20% third",
            t,
            round(btemp),
            round(red * 0.0887 / 0.1005, 4),
            np.round([beam(c) for c in [0, 0.13, 0.2]]),
        )
    tv = np.array(
        [
            tides(a, b, r, k, c, u, y)
            for (r, k, c), u, y in product(
                [
                    (0.11167, 0.32856, 0),
                    (0.10843, 0.34929, 0.126),
                    (0.10635, 0.36361, 0.2),
                ],
                [0.4, 0.6],
                [0.32, 1.0],
            )
        ]
    )
    print(
        "Tides limits (B2, B3)",
        tv.min(0),
        tv.max(0),
        "intermediate",
        tides(a, b, 0.10843, 0.34929, 0.126, 0.5, 0.6),
    )
