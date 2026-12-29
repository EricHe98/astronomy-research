"""Timing in SI seconds relative to BJD(TDB) 2459000.5. Rates in 10^-12 s/s."""

import numpy as np
from scipy.optimize import least_squares

T0 = 59000.0
P0 = 1230.37467
YEAR = 365.25
FAMILIES = {
    "quadratic": (None, None),
    "steady": (0.0, None),
    "wobble": (0.0, 15.0),
    "elm": (-4.86, None),
    "massive": (-8.14, None),
}


def components(t, years):
    a = (t - T0) * 2 * np.pi / (YEAR * years)
    return np.sin(a), np.cos(a) - 1


def phase(t, v, years=None):
    # Columns of v are time of nearest second-harmonic minimum relative
    # to the pivot, period correction (ms), Pdot and two delay coefficients.
    t = np.asarray(t)
    epoch, ms, q, u, w = np.moveaxis(np.asarray(v)[..., :5], -1, 0)
    p = P0 + 0.001 * ms
    dt = (t - T0) * 86400 - epoch
    if years is not None:
        a, b = components(t, years)
        dt = dt - a * u - b * w
    n = dt / p
    return n - 0.5e-12 * q * n * n


def initial(d):
    # Estimate the second-harmonic phase at the literature period.
    y = (d.mag - d.groupby("oid").mag.transform("median")).to_numpy()
    a = np.exp(4j * np.pi * (d.t.to_numpy() - T0) * 86400 / P0)
    return np.angle(y @ a) * P0 / (4 * np.pi)


def seasons(t):
    # Half-year opposite the centre of the observing season for RA 05h.
    return np.floor((t - 57935) / YEAR).astype(int) + 2017


class Clock:
    def __init__(self, d, h=2, freephase=False, drift=False, floors=(0.006, 0.010), exact=True):
        self.d = d
        self.options = dict(h=h, freephase=freephase, drift=drift, floors=floors, exact=exact)
        self.t = d.t.to_numpy()
        self.yr = (self.t - T0) / YEAR
        self.season = seasons(self.t)
        self.code = d.filtercode.to_numpy()
        self.g = self.code == "G"
        self.drift = drift
        self.freephase = freephase
        self.s = np.hypot(d.magerr.to_numpy(), np.where(self.g, *floors))
        self.y = d.mag.to_numpy()
        self.ids, idx = np.unique(d.oid, return_inverse=True)
        self.band, b = np.unique(self.code, return_inverse=True)
        self.const = np.eye(len(self.ids))[idx]
        self.basis = np.eye(len(self.band))[b]
        self.h = h
        self.kernels = [
            np.sinc(j * d.exptime.to_numpy() / P0).astype(complex) for j in range(1, h + 1)
        ]
        if exact:
            for i in np.flatnonzero(self.g):
                dt = np.fromstring(d.dt.iloc[i], sep=",")
                wt = np.fromstring(d.wt.iloc[i], sep=",")
                assert len(dt) == len(wt) and abs(wt.sum() - 1) < 1.0e-6
                for j, a in enumerate(self.kernels, 1):
                    a[i] = np.sinc(j * 4.42 / P0) * (wt @ np.exp(2j * np.pi * j * dt / P0))
        self.labels = [str(x) for x in self.ids]
        for j in range(1, h + 1):
            for part in ("c", "s"):
                if j == 2 and part == "s" and not freephase:
                    continue
                self.labels.extend(f"{b}{j}{part}" for b in self.band)

    def design(self, v, years):
        n = phase(self.t, v[:5], years)
        if self.drift:
            n = n - v[5] * self.yr * (~self.g) / P0
        z = np.exp(2j * np.pi * n)
        cols = [self.const]
        for j, ker in enumerate(self.kernels, 1):
            k = ker * z**j
            cols.append(k.real[:, None] * self.basis)
            if j != 2 or self.freephase:
                cols.append(k.imag[:, None] * self.basis)
        return np.column_stack(cols)

    def model(self, v, years=None):
        X = self.design(v, years)
        a = np.linalg.lstsq(X / self.s[:, None], self.y / self.s, rcond=None)[0]
        return X @ a, a

    def resid(self, v, years=None):
        return (self.model(v, years)[0] - self.y) / self.s

    def fit(self, rate=None, years=None, start=None):
        v = np.array([initial(self.d), 0.0, 0.0, 0.0, 0.0, 0.0])
        if start is not None:
            v[: len(start)] = start
        if rate is not None:
            v[2] = rate
        if years is None:
            v[3:5] = 0.0
        if not self.drift:
            v[5] = 0.0
        idx = np.flatnonzero(
            [
                not self.freephase,
                True,
                rate is None,
                years is not None,
                years is not None,
                self.drift,
            ]
        )

        def unpack(x):
            z = v.copy()
            z[idx] = x
            return z

        def r(x):
            return self.resid(unpack(x), years)

        step = np.array([0.003, 0.00002, 0.0003, 0.003, 0.003, 0.001])[idx]

        def jac(x):
            return np.array(
                [(r(x + u) - r(x - u)) / (2 * g) for u, g in zip(np.diag(step), step)]
            ).T

        res = least_squares(
            r, v[idx], jac=jac, x_scale="jac", ftol=1.0e-10, xtol=1.0e-9, max_nfev=500
        )
        if not res.success:
            raise ValueError(res.message)
        x = unpack(res.x)
        y, b = self.model(x, years)
        chi = res.fun @ res.fun
        dof = len(y) - len(b) - len(idx)
        cov = np.zeros((6, 6))
        cov[np.ix_(idx, idx)] = np.linalg.inv(res.jac.T @ res.jac) * max(1, chi / dof)
        return dict(v=x, chi=chi, dof=dof, formal=cov, coef=dict(zip(self.labels, b)))

    def assess(self, rate, years, start=None):
        f = self.fit(rate, years, start)
        drops = {}
        for s in np.unique(self.season):
            d = self.d[self.season != s]
            z = type(self)(d, **self.options).fit(rate, years, f["v"])
            drops[int(s)] = z["v"]
        a = np.stack(list(drops.values()))
        f["drop"] = drops
        f["jk"] = np.cov(a.T, ddof=0) * (len(drops) - 1)
        return f


def grid(d, daily=0):
    """Initial scan only. Rank double-wave coherence, then refit all modes."""
    t = d.t.to_numpy()
    w = 1 / (d.magerr.to_numpy() ** 2 + np.where(d.filtercode.to_numpy() == "G", 0.006, 0.01) ** 2)
    y = (d.mag - d.groupby("oid").mag.transform("median")).to_numpy()
    p = 2 * 86400 / (2 * 86400 / P0 + daily)
    n = (t - T0) * 86400 / p
    xs = np.arange(-7, 7.01, 0.125)
    qs = np.arange(-45, 45.01, 1.5)
    f = np.exp(4j * np.pi * ((n % 1)[None, :] - 0.001 * xs[:, None] * n / p))
    g = np.exp(-2j * np.pi * 1e-12 * qs[:, None] * n**2)
    z = (f * (w * y)) @ g.T
    return xs + 1e3 * (p - P0), qs, z


def modes(d, fitter=Clock, rate=None):
    from scipy.ndimage import maximum_filter

    c = fitter(d)
    peaks = []
    for daily in [0.0, -1.0, 1.0, -1.00273791, 1.00273791, -0.5, 0.5]:
        x, q, z = grid(d, daily)
        if rate == 0:
            z = z[:, q == 0]
            q = np.array([0.0])
        amp = abs(z)
        a, b = np.where(amp == maximum_filter(amp, size=(5, 5)))
        for j in np.argsort(-amp[a, b])[: (14 if daily == 0 else 2)]:
            i, k = a[j], b[j]
            v = [np.angle(z[i, k]) * P0 / (4 * np.pi), x[i], q[k]]
            f = c.fit(rate=rate, start=v)
            if not any(np.all(np.abs(f["v"][1:3] - p["v"][1:3]) < [0.005, 0.05]) for p in peaks):
                peaks.append(dict(daily=daily, v=f["v"], chi=f["chi"]))
    return sorted(peaks, key=lambda p: p["chi"])
