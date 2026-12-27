"""Keplerian fits to Gaia along-scan transit medians.

The model is five astrometric offsets plus an orbit. Thiele-Innes constants
enter linearly, so only period, eccentricity and mean anomaly need a
nonlinear search. Nothing here knows any published period.

Data rows are (t_days, scan_angle_deg, parallax_factor, along_mas, sigma_mas).
Along-scan displacement is sin(theta) in right ascension plus cos(theta) in
declination, matching Gaia's scan position angle.
"""

import numpy as np
from scipy.optimize import least_squares


def kepler_xy(t, period, ecc, m0, t0):
    """Elliptical rectangular coordinates X, Y at times t."""
    m = m0 + 2 * np.pi * (t - t0) / period
    m = (m + np.pi) % (2 * np.pi) - np.pi
    e_anom = m + ecc * np.sin(m)
    for _ in range(50):
        step = (e_anom - ecc * np.sin(e_anom) - m) / (1 - ecc * np.cos(e_anom))
        e_anom = e_anom - step
        if np.max(np.abs(step)) < 1e-12:
            break
    return np.cos(e_anom) - ecc, np.sqrt(1 - ecc**2) * np.sin(e_anom)


class AlongScan:
    def __init__(self, rows):
        a = np.asarray(rows, float).reshape(-1, 5)
        a = a[np.argsort(a[:, 0])]
        self.t, theta, self.pf, self.y, self.e = a.T
        self.t0 = float(np.mean(self.t))
        self.s = np.sin(np.radians(theta))
        self.c = np.cos(np.radians(theta))
        dt = (self.t - self.t0) / 365.25
        # dRA*, dDec, pmRA, pmDec, parallax
        self.base = np.column_stack([self.s, self.c, dt * self.s, dt * self.c, self.pf])
        self.w = 1.0 / self.e

    def orbit_cols(self, period, ecc, m0):
        x, yy = kepler_xy(self.t, period, ecc, m0, self.t0)
        # Columns for A, B, F, G: dDec = A X + F Y, dRA* = B X + G Y
        return np.column_stack([self.c * x, self.s * x, self.c * yy, self.s * yy])

    def solve(self, extra=None, fixed_parallax=None):
        base, y = self.base, self.y
        if fixed_parallax is not None:
            y = y - fixed_parallax * self.pf
            base = base[:, :4]
        x = base if extra is None else np.column_stack([base, extra])
        xw, yw = x * self.w[:, None], y * self.w
        beta, *_ = np.linalg.lstsq(xw, yw, rcond=None)
        resid = y - x @ beta
        return beta, resid, float(np.sum((resid * self.w) ** 2))

    def five(self, fixed_parallax=None):
        beta, resid, chi2 = self.solve(fixed_parallax=fixed_parallax)
        return dict(chi2=chi2, n=len(self.t), dof=len(self.t) - len(beta),
                    parallax=float(beta[4]) if fixed_parallax is None else fixed_parallax,
                    resid_mad=float(1.4826 * np.median(np.abs(resid - np.median(resid)))))

    def scan(self, pmin=10.0, pmax=9000.0, fixed_parallax=None):
        """Circular-orbit periodogram: chi2 against frequency."""
        span = float(np.ptp(self.t)) or 1.0
        freqs = np.arange(1 / pmax, 1 / pmin, 1 / (8 * span))
        base, y = self.base, self.y
        if fixed_parallax is not None:
            y = y - fixed_parallax * self.pf
            base = base[:, :4]
        q, _ = np.linalg.qr(base * self.w[:, None])
        yw = y * self.w
        y_res = yw - q @ (q.T @ yw)
        chi2 = np.empty(len(freqs))
        for i, f in enumerate(freqs):
            cols = self.orbit_cols(1 / f, 0.0, 0.0) * self.w[:, None]
            cols = cols - q @ (q.T @ cols)
            beta, *_ = np.linalg.lstsq(cols, y_res, rcond=None)
            chi2[i] = np.sum((y_res - cols @ beta) ** 2)
        return 1 / freqs, chi2

    @staticmethod
    def peaks(periods, chi2, span):
        """Best period and the strongest rival at least one resolution away."""
        j = int(np.argmin(chi2))
        far = np.abs(1 / periods - 1 / periods[j]) > 2 / span
        k = int(np.flatnonzero(far)[np.argmin(chi2[far])]) if far.any() else j
        return (float(periods[j]), float(chi2[j])), (float(periods[k]), float(chi2[k]))

    def kepler(self, period0, ecc0=0.1, m00=0.0, fixed_parallax=None,
               period_bounds=(5.0, 20000.0)):
        period0 = min(max(float(period0), period_bounds[0] * 1.01),
                      period_bounds[1] * 0.99)
        def resid(p):
            period, ecc, m0 = np.exp(p[0]), p[1], p[2]
            _, r, _ = self.solve(self.orbit_cols(period, ecc, m0),
                                 fixed_parallax=fixed_parallax)
            return r * self.w

        best = None
        for m0 in (m00, m00 + np.pi / 2, m00 + np.pi, m00 + 3 * np.pi / 2):
            try:
                fit = least_squares(
                    resid, [np.log(period0), min(max(ecc0, 0.0), 0.8), m0],
                    bounds=([np.log(period_bounds[0]), 0.0, -4 * np.pi],
                            [np.log(period_bounds[1]), 0.85, 4 * np.pi]),
                    method="trf", xtol=1e-10, ftol=1e-10,
                )
            except Exception:
                continue
            if best is None or np.sum(fit.fun**2) < np.sum(best.fun**2):
                best = fit
        period, ecc, m0 = float(np.exp(best.x[0])), float(best.x[1]), float(best.x[2])
        beta, r, chi2 = self.solve(self.orbit_cols(period, ecc, m0),
                                   fixed_parallax=fixed_parallax)
        n_base = 4 if fixed_parallax is not None else 5
        a, b, f, g = beta[n_base:n_base + 4]
        elements = thiele_innes_to_elements(a, b, f, g)
        five = self.five(fixed_parallax=fixed_parallax)
        dof = len(self.t) - n_base - 7
        return dict(
            period=period, eccentricity=ecc, m0=float(m0 % (2 * np.pi)),
            t0=self.t0, chi2=chi2, dof=int(dof), n=len(self.t),
            chi2_five=five["chi2"], dchi2=five["chi2"] - chi2,
            score=(five["chi2"] - chi2) / max(chi2 / max(dof, 1), 1e-9),
            parallax=float(beta[4]) if fixed_parallax is None else float(fixed_parallax),
            pmra_offset=float(beta[2]), pmdec_offset=float(beta[3]),
            thiele=[float(a), float(b), float(f), float(g)],
            resid_mad=float(1.4826 * np.median(np.abs(r - np.median(r)))),
            **elements,
        )


def elements_to_thiele_innes(a_mas, inc_deg, omega_deg, node_deg):
    i, w, o = np.radians([inc_deg, omega_deg, node_deg])
    return (
        a_mas * (np.cos(w) * np.cos(o) - np.sin(w) * np.sin(o) * np.cos(i)),
        a_mas * (np.cos(w) * np.sin(o) + np.sin(w) * np.cos(o) * np.cos(i)),
        a_mas * (-np.sin(w) * np.cos(o) - np.cos(w) * np.sin(o) * np.cos(i)),
        a_mas * (-np.sin(w) * np.sin(o) + np.cos(w) * np.cos(o) * np.cos(i)),
    )


def thiele_innes_to_elements(a, b, f, g):
    u = (a**2 + b**2 + f**2 + g**2) / 2
    j = a * g - b * f  # = a_mas^2 cos(i)
    disc = np.sqrt(max(u**2 - j**2, 0.0))
    a_mas = np.sqrt(u + disc)
    if a_mas == 0:
        return dict(semi_major_mas=0.0, inclination=float("nan"),
                    omega=float("nan"), node=float("nan"))
    inc = np.arccos(np.clip(j / a_mas**2, -1, 1))
    # omega + node and omega - node from the standard sums.
    s1, c1 = b - f, a + g   # proportional to sin/cos(omega+node) * (1+cos i)
    s2, c2 = -b - f, a - g  # proportional to sin/cos(omega-node) * (1-cos i)
    plus = np.arctan2(s1, c1)
    minus = np.arctan2(s2, c2)
    omega = (plus + minus) / 2
    node = (plus - minus) / 2
    # The half-angle split has a 180-degree ambiguity; pick the branch that
    # reproduces the constants.
    for dw, do in ((0, 0), (np.pi, np.pi), (np.pi, 0), (0, np.pi)):
        trial = elements_to_thiele_innes(a_mas, np.degrees(inc),
                                         np.degrees(omega + dw), np.degrees(node + do))
        if np.allclose(trial, (a, b, f, g), atol=1e-8 * max(a_mas, 1)):
            omega, node = omega + dw, node + do
            break
    return dict(semi_major_mas=float(a_mas), inclination=float(np.degrees(inc)),
                omega=float(np.degrees(omega) % 360), node=float(np.degrees(node) % 360))


def bootstrap(rows, fit, draws=200, seed=0, fixed_parallax=None):
    """Resample transits with replacement; refit from the full-data solution."""
    rows = np.asarray(rows, float)
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(draws):
        pick = rows[rng.integers(0, len(rows), len(rows))]
        if len(np.unique(pick[:, 0])) < 15:
            continue
        try:
            r = AlongScan(pick).kepler(
                fit["period"], fit["eccentricity"],
                fit["m0"] + 2 * np.pi * (float(np.mean(pick[:, 0])) - fit["t0"]) / fit["period"],
                fixed_parallax=fixed_parallax)
        except Exception:
            continue
        # Keep only draws that stayed on the same period peak; the fraction
        # that wandered is itself reported by the caller.
        out.append(r)
    return out


def summarise_draws(draws, fit):
    if not draws:
        return dict(n_draws=0, frac_same_peak=0.0)
    same = [d for d in draws if abs(d["period"] / fit["period"] - 1) < 0.25]
    result = dict(n_draws=len(draws), frac_same_peak=len(same) / len(draws))
    for k in ("period", "eccentricity", "inclination", "semi_major_mas", "parallax", "node"):
        v = np.array([d[k] for d in same], float)
        v = v[np.isfinite(v)]
        if len(v):
            result[k + "_lo"], result[k + "_hi"] = (float(np.percentile(v, 16)),
                                                    float(np.percentile(v, 84)))
    return result
