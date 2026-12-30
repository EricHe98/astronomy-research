"""Circular-equivalent mass and the dynamical limits of the light-time picture."""

import numpy as np
from scipy.optimize import brentq
from spectra import P, CK

GM = 1.3271244e11  # nominal solar mass parameter, km^3/s^2
YEAR = 365.25
RSUN = 695700.0


def massfun(k, e=0.0):
    return P * 86400 * k**3 * (1 - e**2) ** 1.5 / (2 * np.pi * GM)


def companion(k, mb=0.75, inc=90.0, e=0):
    f = massfun(k, e)
    return brentq(
        lambda m: (m * np.sin(np.radians(inc))) ** 3 / (m + mb) ** 2 - f, 0.0, 5.0
    )


def physical(k):
    mc = companion(k)
    sep = (GM * (0.75 + mc) * (P * 86400 / (2 * np.pi)) ** 2) ** (1 / 3)
    print(
        "Mass function, M(C), nominal inner separation in R_sun",
        massfun(k),
        mc,
        sep / RSUN,
    )
    print(
        "Synchronous rotation of a 0.72-solar-radius star",
        2 * np.pi * 0.72 * RSUN / (P * 86400),
    )
    for m in [0.55, 0.75, 0.95]:
        print(
            "Assumed B mass",
            m,
            "C circular, i=85 deg, e=.1 fixed K",
            companion(k, m),
            companion(k, m, 85),
            companion(k, m, 90, 0.1),
        )
    pair = -CK * 0.131 / (P * 86400)
    print(
        "Light-time prediction in km/s/year for pair, A, and relative",
        pair,
        -pair * 0.94 / 1.45,
        pair * (1 + 0.94 / 1.45),
    )
    print(
        "Maximum acceleration separation in AU",
        np.sqrt(GM * 1.45 * YEAR * 86400 / abs(pair)) / 149597870.7,
    )


def drift(d, diag):
    from calibrate import unpack
    from tracks import fit, signal, peak
    from spectra import V

    m, p = unpack(d, "base")
    u = signal(m[:, 0])
    yy = m[:, 0] > (2457000 if len(m) == 11 else 2460676)
    vel = np.array(
        [
            [peak(V, row) if np.max(row) > 0 else np.nan for row in a]
            for a in d["primary"]
        ]
    )
    fixed = np.array([diag[f"a{j}"] for j in range(3)])

    def avg(x, mask):
        return np.average(np.nanmedian(x[:, mask], axis=0), weights=m[mask, 4] ** 2)

    for idx in [~yy, yy]:
        est = fit(p, u, idx)
        print(
            "Relative velocity B to A",
            m[idx, 0].mean(),
            est[:2],
            avg(vel, idx),
            avg(fixed, idx),
            est[1] - avg(fixed, idx),
        )
    print(
        "Median velocities by band, pre/post correction",
        np.nanmedian(vel, axis=1),
        np.nanmedian(fixed, axis=1),
    )
    return vel, fixed
