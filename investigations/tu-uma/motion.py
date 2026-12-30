"""Fit a projected, independently timed orbit to along-scan measurements."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares, brentq
from sky import phi, plate, xy, noise, REF, YEAR, ROOT, read

# P (days), e, time of periastron (MJD), argument of periastron (deg), a sin i (au)
L2 = np.array([8499.0, 0.686, 47123.5, 184.1, 2.99])
L1 = np.array([23.30 * YEAR, 0.663, 47091.5, 181.3, 2.91])
BROWN = np.array(
    [34 * YEAR, 0.7353, 50470.5, 267.0, 10.1 * 0.077 / 1.077 * np.sin(np.deg2rad(49.4))]
)


def functions(t, orbit):
    p, e, t0, w, a = orbit
    z = xy(t, p, e, 2 * np.pi * (REF - t0) / p)
    c, s = np.cos(np.deg2rad(w)), np.sin(np.deg2rad(w))
    return z @ np.array([[c, s], [-s, c]])


def fmass(orbit):
    return orbit[4] ** 3 / (orbit[0] / YEAR) ** 2


def sini(m2, m1=0.6, orbit=L2):
    return (fmass(orbit) * (m1 + m2) ** 2) ** (1 / 3) / m2


def companion(i, m1=0.6, orbit=L2):
    q = fmass(orbit)
    s = np.sin(i)
    if s < 1e-3:
        return np.inf
    return brentq(lambda m: m**3 * s**3 / (m + m1) ** 2 - q, 0.001, 1e10)


def apparent(t, orbit, i, node, light=1.0):
    # East and north in au. node measured east of north.
    x, y = functions(np.asarray(t), orbit).T
    c, s = np.cos(node), np.sin(node)
    return (
        light
        * orbit[4]
        / np.sin(i)
        * np.c_[s * x + c * y * np.cos(i), c * x - s * y * np.cos(i)]
    )


def parvector(d, orbit, i, node, light=1.0):
    return np.sum(phi(d) * apparent(d.mjd.values, orbit, i, node, light), axis=1)


def combined(
    d, u, floor=0.25, frame=(1.0, 0.4), hipscale=1.3, persp=0.0, nuisance=None
):
    # Frame offsets and spin prior scales (mas, mas/yr) are nuisance terms,
    # fitted simultaneously with the shared astrometry. Final rows are penalties.
    x = plate(d)
    y = d.al.to_numpy()
    w = noise(d, floor)
    if nuisance is not None:
        n = np.asarray(nuisance)
        if n.ndim == 1:
            n = n[:, None]
        x = np.c_[x, n]
    if u is None:
        return x, y, w
    t = (u.mjd.to_numpy() - 48348.5625) / YEAR
    b = phi(u)
    h = np.c_[plate(u), np.zeros((len(t), x.shape[1] - 5))]
    a = np.block(
        [
            [x, np.zeros((len(x), 4))],
            [h, b, b * t[:, None]],
            [np.zeros((4, x.shape[1])), np.eye(4)],
        ]
    )
    return (
        a,
        np.r_[y, u.al.values - persp, np.zeros(4)],
        np.r_[w, u.err.values * hipscale, np.repeat(frame, 2)],
    )


class Orbit:
    def __init__(self, d, u=None, orbit=L2, light=1.0, **kw):
        self.d, self.u, self.orbit = d, u, orbit
        x, y, self.w = combined(d, u, **kw)
        self.x = x
        self.y = y
        self.basis = np.delete(x, 4, axis=1) / self.w[:, None]
        self.inv = np.linalg.pinv(self.basis)
        z = pd.concat([d, u], ignore_index=True) if u is not None else d
        ex, ny = phi(z).T
        a, b = functions(z.mjd.values, orbit).T
        g = np.c_[ex * a, ny * a, ex * b, ny * b]
        if u is not None:
            g = np.vstack((g, np.zeros((4, 4))))
        self.mat = np.c_[y, x[:, 4], g * orbit[4] * light] / self.w[:, None]
        self.ortho = self.mat - self.basis @ (self.inv @ self.mat)
        self.gram = self.ortho.T @ self.ortho
        self.zero = self.fixed(None, 0)

    def fixed(self, i, node):
        q = np.zeros(4)
        if i is not None:
            s, c = np.sin(node), np.cos(node)
            q = np.r_[s, c, c * np.cos(i), -s * np.cos(i)] / np.sin(i)
        y = self.ortho[:, 0]
        v = self.ortho[:, 1:] @ np.r_[1, q]
        plx = (v @ y) / (v @ v)
        b = np.insert(
            self.inv @ (self.mat[:, 0] - self.mat[:, 1:] @ np.r_[1, q] * plx), 4, plx
        )
        r = y - plx * v
        return r @ r, b, r

    def grid(self, inc, n=120):
        i = np.asarray(inc).reshape(-1, 1)
        nodes = np.arange(n) * (2 * np.pi / n)
        s = np.sin(nodes) / np.sin(i)
        c = np.cos(nodes) / np.sin(i)
        z = np.stack([np.ones_like(s), s, c, c * np.cos(i), -s * np.cos(i)], axis=-1)
        g = self.gram
        cost = g[0, 0] - (z @ g[0, 1:]) ** 2 / np.sum((z @ g[1:, 1:]) * z, axis=-1)
        return nodes, cost

    def fit(self, fixed=None, hemi=0):
        # Search both directions. Refine the best grid start in each selected hemisphere.
        ic = (
            np.deg2rad(np.arange(1.0, 180.0))
            if fixed is None
            else np.array([fixed, np.pi - fixed])
        )
        no, cost = self.grid(ic)
        rows = []
        for sign, k in [(1, ic <= np.pi / 2), (-1, ic >= np.pi / 2)]:
            if hemi and sign != hemi:
                continue
            if not np.any(k):
                continue
            a, b = np.unravel_index(np.argmin(cost[k]), cost[k].shape)
            i = ic[k][a]
            n = no[b]

            def fun(z):
                ang = z[0] if fixed is None else i
                s, c = np.sin(z[-1]), np.cos(z[-1])
                q = np.r_[s, c, c * np.cos(ang), -s * np.cos(ang)] / np.sin(ang)
                y = self.ortho[:, 0]
                v = self.ortho[:, 1:] @ np.r_[1, q]
                return y - v * ((v @ y) / (v @ v))

            v = least_squares(
                fun,
                [i, n] if fixed is None else [n],
                bounds=(
                    (
                        [0.003 if sign == 1 else np.pi / 2, -np.inf],
                        [np.pi / 2 if sign == 1 else np.pi - 0.003, np.inf],
                    )
                    if fixed is None
                    else (-np.inf, np.inf)
                ),
                ftol=1e-11,
                xtol=1e-11,
            )
            assert v.success
            a = v.x[0] if fixed is None else i
            b = v.x[-1] % (2 * np.pi)
            loss, beta, r = self.fixed(a, b)
            rows.append((loss, a, b, beta, r))
        return min(rows, key=lambda a: a[0])

    def describe(self, sol, m1=0.6):
        cost, i, n, b, r = sol
        return np.array(
            [
                self.zero[0],
                cost,
                np.rad2deg(i),
                np.rad2deg(n),
                b[4],
                companion(i, m1, self.orbit),
                self.orbit[4] * b[4] / np.sin(i),
                np.std((r * self.w)[: len(self.d)]),
            ]
        )


def standard():
    d = read("standards")
    d = d[d.source_id.str.startswith("23")]
    h = pd.read_csv(ROOT / "standard-hip.csv")
    h = h[h.accepted]
    for u in (None, h):
        m = Orbit(d, u, BROWN)
        sol = m.fit()
        print(
            "brown dwarf",
            u is not None,
            m.describe(sol, 0.82).round(5),
            sol[3].round(4),
        )
        print("locked inclination", m.describe(m.fit(np.radians(49.4)), 0.82).round(4))


if __name__ == "__main__":
    standard()
