"""Period search and conditional angular limits. Angles north, east."""

import numpy as np
from scipy.optimize import least_squares

CUT = 7936.875
MJ = 1047.35
MSTAR = 1.55
PLX = 33.44


def alpha(period, mass):
    """Dark-companion reflex semi-major axis in mas, period in days."""
    m = np.asarray(mass) / MJ
    return (
        PLX
        * ((MSTAR + m) * (np.asarray(period) / 365.25) ** 2) ** (1 / 3)
        * m
        / (MSTAR + m)
    )


def plate(a):
    dt = (a[:, 0] - CUT) / 365.25
    return np.c_[a[:, 4:6], a[:, 4:6] * dt[:, None], a[:, 6]]


def shape(t, period, e=0.0, phase=0.0):
    m = (
        2
        * np.pi
        * ((t - CUT) / np.asarray(period)[..., None] + np.asarray(phase)[..., None])
    )
    e = np.asarray(e)[..., None]
    E = m.copy()
    for _ in range(9):
        E -= (E - m - e * np.sin(E)) / (1 - e * np.cos(E))
    return np.stack([np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)], axis=-1)


def design(a, period, e=0.0, phase=0.0):
    xy = shape(a[:, 0], period, e, phase)
    return (xy[..., None] * a[:, 4:6][:, None, :]).reshape((*xy.shape[:-1], 4))


def orient(node, ci, omega):
    co, so = np.cos(node), np.sin(node)
    cw, sw = np.cos(omega), np.sin(omega)
    return np.stack(
        [
            cw * co - sw * ci * so,
            cw * so + sw * ci * co,
            -sw * co - cw * ci * so,
            -sw * so + cw * ci * co,
        ],
        axis=-1,
    )


def size(beta):
    return np.linalg.svd(beta.reshape(*beta.shape[:-1], 2, 2), compute_uv=False)[..., 0]


def weights(a, floor):
    return np.hypot(a[:, 8], floor)


def partial(v, q):
    return v - q @ (q.T @ v)


def groups(a):
    return np.cumsum(np.r_[False, np.diff(a[:, 0]) > 1])


def scan_grid(a, minimum=30.0, maximum=2600.0, over=7, ell=True):
    n = int(np.ceil((1 / minimum - 1 / maximum) * np.ptp(a[:, 0]) * over)) + 1
    periods = 1 / np.linspace(1 / maximum, 1 / minimum, n)
    nodes = [(0.0, 0.0)]
    if ell:
        nodes.extend((e, v / n) for e, n in [(0.35, 4), (0.65, 8)] for v in range(n))
    return np.array([(p, e, v) for e, v in nodes for p in periods])


class Search:
    def __init__(self, a, floor=0.10, grid=None, nuisance=None):
        self.a = a
        self.err = weights(a, floor)
        self.plate = plate(a) if nuisance is None else np.c_[plate(a), nuisance]
        self.q = np.linalg.qr(self.plate / self.err[:, None])[0]
        if grid is None:
            grid = scan_grid(a)
        self.grid = grid
        X = design(a, *grid.T) / self.err[None, :, None]
        Z = X - self.q @ (self.q.T @ X)
        U, _R = np.linalg.qr(Z)
        self.bank = U.swapaxes(1, 2).reshape(-1, len(a)).copy()

    def scores(self, y):
        v = partial(y.reshape(len(self.a), -1) / self.err[:, None], self.q)
        power = (self.bank @ v).reshape(len(self.grid), 4, -1)
        return (power**2).sum(1), np.sum(v * v, axis=0)

    def fit(self, y, orbit):
        z = design(self.a, *orbit)
        x = np.c_[self.plate, z] / self.err[:, None]
        coeff = np.linalg.lstsq(x, y / self.err, rcond=None)[0]
        r = y / self.err - x @ coeff
        null = partial(y / self.err, self.q)
        return {
            "cost": r @ r,
            "gain": null @ null - r @ r,
            "amp": float(size(coeff[-4:])),
            "coef": coeff[-4:],
            "r": r,
            "orbit": np.asarray(orbit),
        }

    def refine(self, y, minimum=30.0, maximum=2600.0, peaks=8):
        score, _ = self.scores(y)
        trials = []
        freqs = []

        def fun(v):
            return self.fit(y, (1 / v[0], v[1], v[2]))["r"]

        for i in np.argsort(-score[:, 0]):
            period, e, ph = self.grid[i]
            freq = 1 / period
            if any(abs(freq - g) * np.ptp(self.a[:, 0]) < 0.4 for g in freqs):
                continue
            freqs.append(freq)
            start = [freq, max(0.02, e), ph]
            r = least_squares(
                fun,
                start,
                bounds=([1 / maximum, 0.0, ph - 1], [1 / minimum, 0.85, ph + 1]),
                x_scale="jac",
                ftol=1e-8,
                max_nfev=120,
            )
            result = self.fit(y, (1 / r.x[0], r.x[1], r.x[2] % 1))
            result["seed"] = self.grid[i]
            result["ok"] = r.success
            if not any(
                abs(result["orbit"][0] / other["orbit"][0] - 1) < 0.001
                for other in trials
            ):
                trials.append(result)
            if len(freqs) == peaks:
                break
        return sorted(trials, key=lambda v: v["cost"])


def outer(a, mass=4.0, pa=142.2):
    """51 Eri b trajectory from Balmer et al. Table 4, relative-only column."""
    sma, e, inc, omega, node = 9.36, 0.574, 152.6, 58.4, 37.1
    inc, omega, node, pa = np.deg2rad([inc, omega, node, pa])
    ci = np.cos(inc)
    f = np.arctan2(np.sin(pa - node) / ci, np.cos(pa - node)) - omega
    E = np.arctan2(np.sqrt(1 - e * e) * np.sin(f), e + np.cos(f))
    period = 365.25 * np.sqrt(sma**3 / 1.55)
    phase = (E - e * np.sin(E)) / (2 * np.pi) + (CUT - 8849.5) / period
    xy = shape(a[:, 0], period, e, phase)
    orb = xy @ orient(node, ci, omega).reshape(2, 2)
    v = PLX * sma * orb
    return -(a[:, 4:6] * v).sum(1) * mass / (MJ * MSTAR + mass), v
