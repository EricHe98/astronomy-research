"""Predictions from published echo delays alone. Positive velocities recede."""

import numpy as np

# Sokoloski et al. 2013, Table 2. Delay ranges describe acceptable matches,
# not Gaussian uncertainties. The last two regions are the predictive check.
REGION = ("N1", "S1", "N2", "S2", "NW", "W")
DELAY = np.array([125.0, 136.0, 156.0, 162.0, 159.0, 164.0])
LOW = np.array([8.0, 5.0, 5.0, 3.0, 1.0, 5.0])
HIGH = np.array([8.0, 5.0, 5.0, 3.0, 10.0, 20.0])
ANGLE = np.array([4.52, 4.99, 5.50, 5.82, 3.99, 3.32])
D_PC = np.array([2600.0, 3550.0, 4800.0])
# West and north offsets in arcsec, never adjusted using gas velocities.
# Figure 3 mask directional centroids with Table 2 radii retained.
XY = np.array(
    [
        [-1.39624, 4.29894],
        [0.31962, -4.97975],
        [-1.07420, 5.39408],
        [0.36936, -5.80827],
        [1.29144, 3.77522],
        [3.30040, -0.36025],
    ]
)
C_AU_D = 299792458.0 * 86400 / 149597870700.0
AU_YR = 149597870.7 / (365.25 * 86400)


def speed(distance_pc, delay=DELAY, angle=ANGLE, age=145.0):
    """Assume the dust and emitting gas coast together from the central star."""
    ct = C_AU_D * np.asarray(delay)
    rho = np.asarray(angle) * distance_pc
    return AU_YR * (ct**2 - rho**2) / (2 * ct * age)


def bracket(distance_pc, positional=0.2):
    """Coordinate, published delay and common-age extremes, no probability law."""
    cases = [
        speed(distance_pc, delay, angle, age)
        for age in (130.0, 165.0)
        for delay in (DELAY - LOW, DELAY + HIGH)
        for angle in (ANGLE - positional, ANGLE + positional)
    ]
    return np.min(cases, axis=0), np.max(cases, axis=0)


if __name__ == "__main__":
    print("Predicted km/s relative to systemic, nominal and sensitivity limits")
    for d in D_PC:
        lo, hi = bracket(d)
        print(
            int(d),
            *[
                f"{n} {v:+.1f} [{l:+.0f}, {h:+.0f}]"
                for n, v, l, h in zip(REGION, speed(d), lo, hi)
            ],
        )
