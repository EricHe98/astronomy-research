"""Differential light times and orbital velocities in units of c."""

import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from astropy.timeseries import LombScargle

TWOPI = 2 * np.pi
GBM = (53531.65, 41.472, -3.7)
BATSE = (48802.79, 41.498, 0)
VELA = (59114.52085, 8.964214, 0)


def cycles(t, T, P, D):
    # Time t = T + P (E + 0.5 Pdot E**2), D = Pdot / 10^-6
    u = (t - T) / P
    return 2 * u / (1 + np.sqrt(1 + 2e-6 * D * u))


def delay(t, T, P, D, axis=368.3, e=0.462, w=310.4, aps=0.0):
    n = cycles(t, T, P, D)
    M = TWOPI * (n % 1)
    E = M
    for _ in range(6):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    o = np.deg2rad(w + aps * (t - 53531.65) / 365.25)
    return axis * (
        (np.cos(E) - e) * np.sin(o) + np.sqrt(1 - e**2) * np.sin(E) * np.cos(o)
    )


def speed(t, span, orb):
    # Average of d(delay)/dt across a frequency observation, a positive velocity is receding.
    d = np.maximum(span, 0.0001)
    return (delay(t + d * 0.5, *orb) - delay(t - d * 0.5, *orb)) / (86400 * d)


def eclipse(t, y):
    # Strongest sinusoid in 6–15 days, followed by a 4-harmonic refinement.
    g = np.isfinite(t + y)
    t, y = t[g], np.clip(y[g], *np.percentile(y[g], [1, 95]))
    tmid = t.mean()
    f, power = LombScargle(t, y).autopower(
        minimum_frequency=1 / 15, maximum_frequency=1 / 6, samples_per_peak=12
    )
    a = f[np.argmax(power)]

    def model(u, f):
        z = TWOPI * u[:, None] * f * np.arange(1, 5)
        return np.column_stack([np.ones(len(z)), np.sin(z), np.cos(z)])

    def cost(f, full=False):
        X = model(t - tmid, f)
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        if full:
            return b
        return np.sum((y - X @ b) ** 2)

    step = 0.4 / np.ptp(t)
    best = minimize_scalar(
        cost, bounds=(a - step, a + step), method="bounded", options={"xatol": 1e-11}
    ).x
    ph = np.arange(-0.5, 0.5, 0.0001)
    z = model(ph, 1.0) @ cost(best, True)
    return 1 / best, tmid + ph[z.argmin()] / best


def window(t, y, span, sig, ref=GBM, mission=0):
    correction = speed(t, span, ref)
    return np.column_stack([t, y, sig, span, correction, t * 0 + mission])


class Pieces:
    """Eliminate each piece's unknown spin and trend before testing residual velocities."""

    def __init__(
        self,
        arr,
        offset=0,
        degree=1,
        floor=0.08,
        center=53531.65,
        groups=None,
        minrows=None,
    ):
        t, y, sig, span, v0, mission = arr.T
        if groups is None:
            groups = np.floor((t - center) / 41.48 + 0.5 - offset) + mission * 10000
        _, g, num = np.unique(groups, return_inverse=True, return_counts=True)
        m = num[g] >= (minrows or (degree + 3))
        self.used = m
        self.t, self.y, self.s, self.span, self.v0, self.src = arr[m].T
        self.w = 1 / np.hypot(self.s, floor)
        self.blocks, self.idx = np.unique(groups[m], return_inverse=True)
        self.base = np.bincount(self.idx, self.t) / np.bincount(self.idx)
        u = (self.t - self.base[self.idx]) / 20
        self.terms = []
        for i in range(degree + 1):
            v = self.w * u**i
            for q in self.terms:
                v = v - q * np.bincount(self.idx, q * v)[self.idx]
            v /= np.sqrt(np.bincount(self.idx, v * v))[self.idx]
            self.terms.append(v)
        self.dof = len(self.idx) - (degree + 1) * len(self.blocks)
        self.freq = (
            np.bincount(self.idx, self.y)[self.idx] / np.bincount(self.idx)[self.idx]
        )
        self.obs = self.project(self.y)

    def project(self, y):
        v = y * self.w
        for q in self.terms:
            v = v - q * np.bincount(self.idx, q * v)[self.idx]
        return v

    def template(self, orb):
        # A monitor already corrected for v0 reports f_intrinsic*(1+v0)/(1+v_true).
        v = speed(self.t, self.span, orb)
        return self.project(self.freq * (self.v0 - v) / (1 + v))

    def resid(self, orb):
        return self.obs - self.template(orb)

    def fit(self, init=GBM, D=None):
        # Epoch in days, period increment in thousandths of a day, derivative in microseconds/second.
        def convert(z):
            return (53531.65 + z[0], 41.472 + 0.001 * z[1], z[2] if D is None else D)

        x0 = [init[0] - 53531.65, (init[1] - 41.472) * 1000]
        if D is None:
            x0.append(init[2])
        result = least_squares(
            lambda z: self.resid(convert(z)),
            x0,
            diff_step=0.00005,
            x_scale="jac",
            ftol=1e-10,
        )
        assert result.success
        return np.asarray(convert(result.x)), result.fun @ result.fun
