"""Predictions for two fragments with small separation speeds in the main belt.

Internal units are the au, TDB day and J2000 equatorial Cartesian frame.
Differential offsets are tangent-plane arcseconds, positive east and north.
"""

from pathlib import Path

import erfa
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.spatial.transform import Rotation

AU = 149597870700.0
MU = 0.01720209895**2
SPEED = 0.01 * 86400 / AU
C = 299792458 * 86400 / AU
ARC = 180 * 3600 / np.pi
MJD0 = 2400000.5
# Inverse solar mass ratios, Mercury through Neptune. Earth includes Moon.
MASS = MU / np.array(
    [
        6023600.0,
        408523.71,
        328900.56,
        3098708.0,
        1047.3486,
        3497.898,
        22902.98,
        19412.24,
    ]
)


def date(s):
    return float((np.datetime64(s, "D") - np.datetime64("1858-11-17", "D")).astype(int))


def day(t):
    return str(np.datetime64("1858-11-17") + np.timedelta64(int(t), "D"))


EPOCH = date("2018-07-03")
B = (date("2011-04-26"), np.array([0.04, 1.1767, -0.064]))
EARLY = (date("2011-12-10"), np.array([-0.723, 0.2715, -0.001]))
LATE = (date("2013-12-23"), np.array([0.724, 0.1661, -0.024]))


def initial():
    # Primary, Hui & Jewitt 2022 Table 3. Heliocentric J2000 ecliptic to equatorial.
    a = 3.007603337
    e = 0.039874582
    mean = (EPOCH - date("2020-09-18") - 0.61468) * (MU / a**3) ** 0.5
    E = mean
    for _ in range(12):
        E = mean + e * np.sin(E)
    rot = Rotation.from_euler(
        "X", 84381.448 / 3600, degrees=True
    ) * Rotation.from_euler("ZXZ", [216.8118502, 9.7434076, 181.37453], degrees=True)
    return np.r_[
        rot.apply(a * np.array([np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E), 0])),
        rot.apply(
            (MU / a) ** 0.5
            / (1 - e * np.cos(E))
            * np.array([-np.sin(E), np.sqrt(1 - e * e) * np.cos(E), 0])
        ),
    ]


def rtn(x):
    radial = x[:3] / np.linalg.norm(x[:3])
    normal = np.cross(radial, x[3:])
    normal /= np.linalg.norm(normal)
    return np.column_stack([radial, np.cross(normal, radial), normal])


class Orbit:
    """Propagate a simultaneous impulse in any direction by a variational solution."""

    def __init__(self, planets=True, end=60690.0):
        self.end = end
        mesh = np.arange(55100.0, end + 10, 2)
        xyz = np.stack([erfa.plan94(MJD0, mesh, j)["p"] for j in range(1, 9)], axis=1)
        self.planets = CubicSpline(mesh, xyz)
        self.mu = np.r_[MU, MASS * planets]
        # State transition matrix with two additional columns for optional
        # radial or transverse differential forces falling as 1/r^2.
        start = np.r_[initial(), np.eye(6, 8).ravel()]

        def arc(end):
            q = solve_ivp(
                self.rhs,
                [EPOCH, end],
                start,
                method="DOP853",
                rtol=3e-12,
                atol=1e-14,
                dense_output=True,
                max_step=12.0,
            )
            assert q.success
            return q.sol

        self.left = arc(55105.0)
        self.right = arc(end)

    def gravity(self, t, x):
        pl = self.planets(t)
        off = np.vstack([-x, pl - x])
        w = self.mu / np.linalg.norm(off, axis=1) ** 3
        a = w @ off - (self.mu[1:] / np.linalg.norm(pl, axis=1) ** 3) @ pl
        tensor = 3 * (off.T * (w / np.sum(off**2, axis=1))) @ off - w.sum() * np.eye(3)
        return a, tensor

    def rhs(self, t, y):
        a, j = self.gravity(t, y[:3])
        mat = y[6:].reshape(6, 8)
        b = j @ mat[:3]
        b[:, 6:] += rtn(y[:6])[:, :2] / (y[:3] @ y[:3])
        return np.r_[y[3:6], a, mat[3:].ravel(), b.ravel()]

    def state(self, t):
        assert 55105 <= t <= self.end
        x = (self.left if t < EPOCH else self.right)(t)
        return x[:6], x[6:].reshape(6, 8)

    def impulse(self, t):
        x, m = self.state(t)
        # Transform velocity in cm/s at separation to the common reference epoch.
        # Optional force parameters in units of 10^-12 au/day² at 1 au.
        return np.vstack(
            [
                np.linalg.solve(
                    m[:, :6],
                    np.column_stack(
                        [
                            np.vstack([np.zeros((3, 3)), rtn(x) * SPEED]),
                            -m[:, 6:] * 1e-12,
                        ]
                    ),
                ),
                np.eye(2, 5, k=3) * 1e-12,
            ]
        )

    def project(self, utc):
        _, tai = erfa.utctai(MJD0, utc)
        t = tai + 32.184 / 86400  # TT for TDB. Periodic correction below 2 ms.
        earth = erfa.epv00(MJD0, t)[0]["p"]
        emit = t
        for _ in range(4):
            z, m = self.state(emit)
            v = z[:3] - earth
            d = np.linalg.norm(v)
            emit = t - d / C
        vec = v / d
        east = np.cross([0, 0, 1], vec)
        east /= np.linalg.norm(east)
        axes = np.stack([east, np.cross(vec, east)])
        retard = np.eye(3) - np.outer(z[3:], vec) / (C + vec @ z[3:])
        return ARC / d * axes @ retard @ m[:3], d

    def matrix(self, times):
        return np.stack([self.project(t)[0] for t in times])


def predict(orb, proj, scenario):
    t, v = scenario
    return proj @ orb.impulse(t)[:, : len(v)] @ v


def prior():
    return np.loadtxt(Path("earlier.csv"), skiprows=1, delimiter=",")
