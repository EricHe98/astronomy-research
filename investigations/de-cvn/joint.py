"""Ground timings and the original eclipse clocks. Eclipses counted from Parsons."""

from pathlib import Path
import numpy as np
import pandas as pd
from sky import T0, P, K, PHI, YEARS, YR, regress, clean, project, LIGHT, CUT
from scipy.linalg import solve_triangular
from scipy.optimize import differential_evolution

ROOT = Path(__file__).resolve().parent


def ground(weak=False):
    a = pd.read_csv(ROOT / "literature.csv")
    t = a.bjd_minus_2450000
    raw = (t - T0 - P * a.cycle) * 86400
    assert (abs(raw) < 3600).all()
    a["oc"] = raw
    a["err"] = np.maximum(1.0, a.error_d * 86400)
    if not weak:
        a = a[a.error_d <= 0.0004]
    rows = []
    for (c, src), g in a.groupby(["cycle", "source"]):
        # Same eclipse, same time reference. Don't divide the error by sqrt(n).
        rows.append(
            [c, g.oc.mean(), max(g.err.min(), np.ptp(g.oc.to_numpy()) / 2), src]
        )
    b = pd.DataFrame(rows, columns="cycle oc err src".split())
    yr = np.floor((T0 + b.cycle * P - 1544.5) / YR).astype(int) + 2000
    b["group"] = b.src + yr.astype(str)
    return b


def han(n, mult=1.0):
    n = np.asarray(n)
    a = 2 * np.pi * P * n / (YR * YEARS) + np.radians(PHI)
    return (2.49e-5 + 7.88e-8 * n - mult * 6.1e-12 * n * n) * 86400 + K * np.sin(a)


def extreme(n, mult=1.0):
    # All signs perfectly aligned. Conservative linear propagation of the
    # printed marginals. Clock parameters shared by all subsequent eclipses.
    a = 2 * np.pi * P * n / (YR * YEARS)
    return (
        (3.35e-5 + 0.32e-5 + 1.5e-8 * np.abs(n) + mult * 0.65e-12 * n**2) * 86400
        + 5.01 * np.abs(np.sin(a + np.radians(PHI)))
        + K
        * np.abs(np.cos(a + np.radians(PHI)))
        * (np.radians(12.5) + np.abs(a) * 0.36 / YEARS)
    )


def pulley(n):
    return ((0.55410 - 0.554043) + (0.364139445 - P) * n - 1.74e-11 * n * n) * 86400


def orbit(t, p, e, f):
    # Time in years relative to CUT. Solve Kepler and retain both axes.
    m = 2 * np.pi * (np.asarray(t)[None, :] / p[:, None] + f[:, None])
    a = m.copy()
    for _ in range(11):
        a -= (a - e[:, None] * np.sin(a) - m) / (1 - e[:, None] * np.cos(a))
    return np.stack(
        [np.cos(a) - e[:, None], np.sqrt(1 - e[:, None] ** 2) * np.sin(a)], axis=2
    )


def times(n):
    return (T0 + P * n - CUT) / YR


def poly(n, order):
    return np.polynomial.polynomial.polyvander(times(n) / 10, order)


class Clock:
    def __init__(self, d, order=1, factor=1):
        self.d = d
        self.n = d.cycle.to_numpy()
        self.t = times(self.n)
        self.order = order
        j = pd.get_dummies(d.group, dtype=float).to_numpy()
        jitter = np.where(d.src == "TESS", 0.0, 3.0)
        c = (
            np.diag(d.err**2) + (j * jitter[:, None]) @ (j * jitter[:, None]).T
        ) * factor**2
        self.w = solve_triangular(np.linalg.cholesky(c), np.eye(len(d)), lower=True)
        self.a = self.w @ poly(self.n, order)
        self.v = self.w @ d.oc.to_numpy()
        self.q = clean(self.a)
        self.r = project(self.q, self.v)
        self.weight = (np.eye(len(d)) - self.q @ self.q.T) @ self.w
        self.cost = self.r @ self.r

    def simple(self, n, model=0):
        def design(x):
            z = poly(x, self.order)
            if model == 2:
                a = 2 * np.pi * P * x / (YR * YEARS)
                z = np.c_[z, np.cos(a), np.sin(a)]
            return z

        def add(x):
            return (
                K * np.sin(2 * np.pi * P * x / (YR * YEARS) + np.deg2rad(PHI))
                if model == 1
                else 0 * x
            )

        y = self.v - self.w @ add(self.n)
        a = self.w @ design(self.n)
        b, r = regress(a, y)
        g = design(n)
        v = g @ np.linalg.inv(a.T @ a) @ g.T
        return (
            g @ b + add(n),
            np.sqrt(np.diag(v)) * max(1, np.sqrt(r @ r / (len(y) - len(b)))),
            r @ r,
            b,
        )


class Joint:
    """Profile the two timing amplitudes exactly for each physical orientation."""

    def __init__(self, c, s=None):
        self.c = c
        self.s = s
        if s is not None:
            from sky import xy

            self.u = xy(s.d)
            self.epoch = (s.d.time.to_numpy() - CUT) / YR
            self.scale = s.plx / LIGHT / s.sig

    def parts(self, x):
        p, e, f, node, ci = x
        a = orbit(self.c.t, p, e, f)
        t = self.c.weight @ a
        rhs = t.transpose(0, 2, 1) @ self.c.r
        h = t.transpose(0, 2, 1) @ t
        if self.s is not None:
            s = self.s
            b = orbit(self.epoch, p, e, f)
            co = np.cos(node[:, None])
            si = np.sin(node[:, None])
            j, k = self.u.T
            al = (co * j + si * k)[:, :, None]
            ac = (-si * j + co * k)[:, :, None]
            # delay = K(sin(omega)*X+cos(omega)*Y) in seconds.
            # sky on nodes = K(cos(omega)*X-sin(omega)*Y)/sin(i)
            z = (
                (al * b[:, :, ::-1] * [-1.0, 1.0] + ac * b * ci[:, None, None])
                * self.scale[None, :, None]
                / np.sqrt(1.0 - ci**2)[:, None, None]
            )
            z = z - s.q @ (s.q.T @ z)
            h += z.transpose(0, 2, 1) @ z
            rhs += z.transpose(0, 2, 1) @ s.v
        else:
            z = None
        coeff = np.linalg.solve(h, rhs[:, :, None])
        return coeff, t, z

    def score(self, x, all_terms=False):
        a, t, z = self.parts(x)
        r = self.c.r - (t @ a)[:, :, 0]
        time = np.sum(r * r, axis=1)
        sky = np.zeros_like(time)
        if self.s is not None:
            w = (z @ a)[:, :, 0]
            sky = np.sum((self.s.v - w) ** 2, axis=1) - self.s.cost
        if all_terms:
            return time, sky, a[:, :, 0]
        return time + sky

    def search(self, period=(8, 40), emax=0.6, seed=348, pop=15):
        bounds = [
            period,
            (0.0, emax),
            (0.0, 1.0) if emax else (0.0, 0.0),
            (0.0, 2 * np.pi),
            (-0.999, 0.999),
        ]
        if self.s is None:
            bounds[3:] = [(0.0, 0.0), (0.0, 0.0)]

        def obj(x):
            return self.score(x) if x.ndim == 2 else self.score(x[:, None])[0]

        if any(a != b for a, b in bounds):
            res = differential_evolution(
                obj,
                bounds,
                vectorized=True,
                updating="deferred",
                popsize=pop,
                seed=seed,
                tol=1.0e-8,
                maxiter=520,
            )
            if not res.success:
                raise ArithmeticError(res.message)
            x = res.x
        else:
            x = np.array([a for a, b in bounds])
        t, s, a = self.score(x[:, None], True)
        return dict(
            period=x[0],
            e=x[1],
            phase=x[2],
            node=x[3],
            ci=x[4],
            ax=a[0, 0],
            ay=a[0, 1],
            k=np.linalg.norm(a[0]),
            time=t[0],
            sky=s[0],
            cost=t[0] + s[0],
        )

    def predict(self, r, n):
        p, e, f = [np.array([r[k]]) for k in ("period", "e", "phase")]

        def signal(m):
            return orbit(times(np.asarray(m)), p, e, f)[0] @ np.array(
                [r["ax"], r["ay"]]
            )

        c = self.c
        b = np.linalg.lstsq(c.a, c.v - c.w @ signal(c.n), rcond=None)[0]
        return signal(n) + poly(n, c.order) @ b
