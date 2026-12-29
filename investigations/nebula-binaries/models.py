"""Orbit and period models, physical arithmetic and injections."""



# --- orbit ---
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
    for k in ("period", "eccentricity", "inclination", "semi_major_mas", "parallax"):
        v = np.array([d[k] for d in same], float)
        v = v[np.isfinite(v)]
        if len(v):
            result[k + "_lo"], result[k + "_hi"] = (float(np.percentile(v, 16)),
                                                    float(np.percentile(v, 84)))
    nodes = np.array([d["node"] for d in same], float)
    if len(nodes):
        result["node_lo"], result["node_hi"] = circular_interval(nodes, fit["node"])
    return result


def profile_period(m, fit, factors=None):
    """Profile chi-squared over period, refitting eccentricity and phase.

    Transit resampling understates long periods badly, because it can't
    see how flat the surface is past the baseline. Inflate errors only for
    reduced chi-squared above unity. The interval is the local crossing
    on each side of the minimum, not a global alias exclusion.
    """
    from scipy.optimize import least_squares
    if factors is None:
        factors = np.unique(np.concatenate([
            np.logspace(-0.7, 0.7, 113), [1.0]]))
    def profile_at(period):
        best = None
        for m0 in (fit["m0"], fit["m0"] + np.pi):
            def resid(p, period=period):
                _, r, _ = m.solve(m.orbit_cols(period, p[0], p[1]))
                return r * m.w
            try:
                got = least_squares(resid, [min(fit["eccentricity"], 0.8), m0],
                                    bounds=([0, -4 * np.pi], [0.85, 4 * np.pi]))
            except (ValueError, np.linalg.LinAlgError):
                continue
            if not got.success or not np.isfinite(got.fun).all():
                continue
            chi2 = float(np.sum(got.fun**2))
            if best is None or chi2 < best[1]:
                beta, _, _ = m.solve(m.orbit_cols(period, got.x[0], got.x[1]))
                el = thiele_innes_to_elements(*beta[5:9])
                best = (period, chi2, float(got.x[0]), el["inclination"], el["node"],
                        float(beta[4]))
        return best

    rows = []
    for factor in factors:
        period = fit["period"] * factor
        if 5 <= period <= 30000:
            best = profile_at(period)
            if best is not None:
                rows.append(best)
    rows = sorted(rows)
    periods = np.array([r[0] for r in rows]); chi2 = np.array([r[1] for r in rows])
    dof = max(fit["dof"], 1)
    scale = max(chi2.min() / dof, 1.0)
    threshold = chi2.min() + scale
    j = int(np.argmin(chi2))
    def crossing(step):
        k = j
        while 0 <= k + step < len(periods) and chi2[k + step] <= threshold:
            k += step
        if not 0 <= k + step < len(periods):
            return float(periods[k]), True
        # The coarse grid brackets the crossing only. Interpolating the
        # cost linearly underestimates both errors for narrow quadratic wells.
        def excess(p):
            row = profile_at(p)
            if row is None:
                raise RuntimeError(f"Refit failed in period profile at {p} d")
            return row[1] - threshold
        a, b = sorted((periods[k], periods[k + step]))
        edge = brentq(excess, a, b, xtol=1e-7)
        if abs(excess(edge)) > 1e-4 * scale:
            raise ValueError("Unresolved mode crossing in the period profile")
        return float(edge), False
    lo, unbounded_low = crossing(-1)
    hi, unbounded_high = crossing(1)
    return dict(periods=[float(x) for x in periods], chi2=[float(x) for x in chi2],
                inclinations=[float(r[3]) for r in rows], lo=lo, hi=hi,
                chi2_min=float(chi2.min()), scale=float(scale),
                unbounded_high=unbounded_high, unbounded_low=unbounded_low)


def circular_interval(values, centre):
    """16-84% interval for an angle, unwrapped around the fitted value."""
    v = (np.asarray(values, float) - centre + 180) % 360 - 180
    return float((centre + np.percentile(v, 16)) % 360), float((centre + np.percentile(v, 84)) % 360)



# --- phot ---
import numpy as np
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

PMIN, PMAX = 0.1, 20.0


def prepare(visits):
    """(t, relative flux, error) with a linear trend removed, nothing clipped."""
    t, flux, ferr, _mag = np.asarray(visits, float).T
    med = np.median(flux)
    y, e = flux / med - 1, np.hypot(ferr / med, 0.002)
    x = np.column_stack([np.ones(len(t)), (t - t.mean()) / 1000])
    beta, *_ = np.linalg.lstsq(x / e[:, None], y / e, rcond=None)
    return t, y - x @ beta + beta[0] * 0, e  # trend and mean both removed


def groups(t, gap=1.0):
    return np.cumsum(np.r_[0, np.diff(t) > gap])


def periodogram(t, y, e):
    ls = LombScargle(t, y, e)
    f, power = ls.autopower(minimum_frequency=1 / PMAX, maximum_frequency=1 / PMIN,
                            samples_per_peak=5)
    span = float(np.ptp(t)) or 1.0
    masked = np.zeros(len(f), bool)
    for n in range(1, 4):  # 4, 8, 12 cycles a day; 12 is past 1/0.1 for safety
        masked |= np.abs(f - 4 * n) < 5 / span
    return f, power, masked


def harmonics(t, y, e, period, t0=0.0, n_harm=2):
    a = 2 * np.pi * (t - t0) / period
    cols = [np.ones(len(t))]
    for k in range(1, n_harm + 1):
        cols += [np.cos(k * a), np.sin(k * a)]
    x = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(x / e[:, None], y / e, rcond=None)
    resid = y - x @ beta
    return beta, float(np.sum((resid / e) ** 2)), resid


def refine(t, y, e, period):
    span = float(np.ptp(t))
    width = period**2 / span  # one resolution element in period
    fit = minimize_scalar(lambda p: harmonics(t, y, e, p)[1],
                          bounds=(max(PMIN, period - width), period + width),
                          method="bounded", options=dict(xatol=period * 1e-9))
    return float(fit.x)


def search(t, y, e, flips=32, seed=0):
    f, power, masked = periodogram(t, y, e)
    usable = np.where(masked, -np.inf, power)
    j = int(np.argmax(usable))
    period = refine(t, y, e, 1 / f[j])
    beta, chi2, resid = harmonics(t, y, e, period)
    chi0 = float(np.sum(((y - np.average(y, weights=1 / e**2)) / e) ** 2))
    result = dict(period=period, power=float(power[j]), chi2=chi2, chi0=chi0,
                  amp1=float(np.hypot(beta[1], beta[2])),
                  amp2=float(np.hypot(beta[3], beta[4])),
                  beta=[float(z) for z in beta], n=len(t),
                  resid_mad=float(1.4826 * np.median(np.abs(resid - np.median(resid)))))
    if flips:
        grp = groups(t)
        rng = np.random.default_rng(seed)
        null = []
        for _ in range(flips):
            sign = rng.choice([-1.0, 1.0], size=grp.max() + 1)[grp]
            _, p2, m2 = periodogram(t, y * sign, e)
            null.append(float(np.max(np.where(m2, -np.inf, p2))))
        result.update(flip_max=float(np.max(null)),
                      flip_ge=int(sum(z >= result["power"] for z in null)),
                      flips=flips)
    return result


def waveform(t, period, beta, t0=0.0):
    a = 2 * np.pi * (t - t0) / period
    return (beta[1] * np.cos(a) + beta[2] * np.sin(a)
            + beta[3] * np.cos(2 * a) + beta[4] * np.sin(2 * a))


def template_test(t, y, e, period, beta, t0=0.0):
    """Does this series carry the Gaia waveform, in phase? One amplitude.

    Also returns the free-phase fit, so a reviewer can see how much better
    cheated phase does. Promotion uses the fixed-phase amplitude only.
    """
    if len(t) < 12:
        return dict(n=len(t), status="too few points")
    g = waveform(t, period, beta, t0)
    if np.std(g) == 0:
        return dict(n=len(t), status="flat template")
    x = np.column_stack([np.ones(len(t)), g])
    w = 1 / e**2
    cov = np.linalg.inv((x.T * w) @ x)
    coef = cov @ ((x.T * w) @ y)
    resid = y - x @ coef
    # Observing-night groups carry the red noise a formal error won't see.
    grp = groups(t, gap=0.5)
    scores = np.array([((x[grp == b].T * w[grp == b]) @ resid[grp == b])
                       for b in np.unique(grp)])
    if len(scores) > 2:
        cov_g = cov @ scores.T @ scores @ cov * len(scores) / (len(scores) - 1)
        sigma = max(np.sqrt(cov[1, 1]), np.sqrt(max(cov_g[1, 1], 0)))
    else:
        sigma = np.sqrt(cov[1, 1])
    free_beta, free_chi2, _ = harmonics(t, y, e, period, t0=t0, n_harm=1)
    phase_gaia = np.arctan2(-beta[2], beta[1])
    phase_free = np.arctan2(-free_beta[2], free_beta[1])
    offset = (phase_free - phase_gaia) / (2 * np.pi)
    return dict(n=len(t), alpha=float(coef[1]), sigma=float(sigma),
                z=float(coef[1] / sigma) if sigma else 0.0,
                chi2=float(np.sum((resid / e) ** 2)),
                free_amp=float(np.hypot(free_beta[1], free_beta[2])),
                phase_offset=float((offset + 0.5) % 1 - 0.5))



# --- physical ---
import numpy as np
from scipy.optimize import brentq


def mass_function(a_mas, parallax_mas, period_days):
    """(a/parallax)^3 / P^2 in solar masses; a/parallax is AU directly."""
    return (a_mas / parallax_mas) ** 3 / (period_days / 365.25) ** 2


def companion_mass(f_m, m1, flux_ratio=0.0, branch="q>l"):
    """M2 on one branch of |q-l|^3 / ((1+q)^2 (1+l)^3), times m1.

    The photocentre vanishes at q=l, so a given wobble generally has two
    solutions. The q<l branch needs the companion to outshine its mass
    share, which is usually implausible for a hot white dwarf beside a
    giant but isn't something the astrometry alone can exclude.
    """
    l = flux_ratio
    def g(q):
        return m1 * abs(q - l) ** 3 / ((1 + q) ** 2 * (1 + l) ** 3) - f_m
    if branch == "q<l":
        if l == 0:
            return float("nan")
        grid = np.concatenate([[0.0], np.logspace(-5, np.log10(l), 300), [l - 1e-12]])
    else:
        grid = np.concatenate([[l + 1e-12], np.logspace(-5, np.log10(50), 500)])
        grid = np.unique(grid[grid > l])
    grid = np.unique(np.clip(grid, 0, None))
    vals = [g(q) for q in grid]
    for i in range(len(grid) - 1):
        if vals[i] == 0:
            return float(m1 * grid[i])
        if vals[i] * vals[i + 1] < 0:
            return float(m1 * brentq(g, grid[i], grid[i + 1]))
    return float("nan")


def mass_bounds(draws, m1_range=(0.5, 0.7), flux_ratios=(0.0, 0.1, 0.3, 1.0)):
    """Propagate bootstrap draws, keeping a, parallax and period correlated."""
    out = {}
    f = np.array([mass_function(d["semi_major_mas"], d["parallax"], d["period"])
                  for d in draws if d["parallax"] > 0])
    f = f[np.isfinite(f)]
    if not len(f):
        return dict(status="no positive-parallax draws")
    out["f_m"] = [float(np.percentile(f, q)) for q in (16, 50, 84)]
    out["a_au"] = [float(np.percentile(
        [d["semi_major_mas"] / d["parallax"] for d in draws if d["parallax"] > 0], q))
        for q in (16, 50, 84)]
    for l in flux_ratios:
        masses = []
        for m1 in m1_range:
            masses.append([companion_mass(float(np.percentile(f, q)), m1, l)
                           for q in (16, 50, 84)])
        out[f"m2_l{l}"] = masses  # [m1 low, m1 high] x [16, 50, 84]
        if l:
            out[f"m2_low_l{l}"] = [[companion_mass(float(np.percentile(f, q)), m1, l,
                                                    branch="q<l")
                                     for q in (16, 50, 84)] for m1 in m1_range]
    return out


def folded(inclination):
    i = np.asarray(inclination, float) % 360
    i = np.where(i > 180, 360 - i, i)
    return np.minimum(i, 180 - i)


def axis_angle(inc_deg, node_deg, theta_deg, pa_axis_deg):
    """Both acute angles between an astrometric orbit and a nebula axis.

    Astrometry alone can't tell Omega from Omega+180 degrees, with omega
    shifting too and inclination fixed. That shift mirrors only the sky
    components of the orbital normal, not its line-of-sight component, so
    it doesn't cancel against the nebula's missing arrow. There are two
    distinct answers,

        psi = arccos |cos i cos theta +/- sin i sin theta sin(PA-Omega)|,

    and signed radial velocities plus known receding-lobe kinematics are
    what choose between them. Returns the pair in formula order.
    """
    i, o, th, pa = map(np.radians, (np.asarray(inc_deg, float),
                                    np.asarray(node_deg, float),
                                    np.asarray(theta_deg, float),
                                    np.asarray(pa_axis_deg, float)))
    base = np.cos(i) * np.cos(th)
    term = np.sin(i) * np.sin(th) * np.sin(pa - o)
    out = [np.degrees(np.arccos(np.clip(np.abs(base + s * term), 0, 1)))
           for s in (1, -1)]
    if np.ndim(out[0]) == 0:
        return float(out[0]), float(out[1])
    return out[0], out[1]


def signed_axis_angle(inc_deg, node_deg, theta_deg, pa_receding_deg):
    """Angle once RVs fix the ascending node and kinematics fix the lobe.

    `node_deg` is then the true ascending node of the primary and
    `pa_receding_deg` points at the receding lobe, so both vectors carry
    arrows and no absolute value is taken.
    """
    i, o = np.radians(inc_deg), np.radians(node_deg)
    # Orbital normal in east, north, away-from-observer coordinates.
    a = np.array([np.sin(i) * np.cos(o), -np.sin(i) * np.sin(o), -np.cos(i)])
    th, p = np.radians(theta_deg), np.radians(pa_receding_deg)
    b = np.array([np.sin(th) * np.sin(p), np.sin(th) * np.cos(p), np.cos(th)])
    angle = float(np.degrees(np.arccos(np.clip(a @ b, -1, 1))))
    return min(angle, 180 - angle)


def alignment(pairs, draws=200000, seed=3132):
    """Pre-declared statistic: mean |folded orbital i - nebula theta|.

    `pairs` holds (i, i_lo, i_hi, theta_low, theta_high) per object, where
    the nebula range is sampled as a range because the literature rarely
    gives a Gaussian error. The null draws isotropic orbital normals and
    puts them through the same folding. Fewer than four pairs means no
    headline p-value, per the registration; the number still gets returned
    for the journal, labelled as descriptive.
    """
    rng = np.random.default_rng(seed)
    obs, null = [], []
    for _ in range(2000):
        diffs = []
        for i, lo, hi, tlo, thi in pairs:
            sigma = max((hi - lo) / 2, 0.5)
            diffs.append(abs(folded(rng.normal(i, sigma))
                             - rng.uniform(tlo, thi)))
        obs.append(np.mean(diffs))
    theta_mid = np.array([(p[3] + p[4]) / 2 for p in pairs])
    iso = np.degrees(np.arccos(rng.uniform(0, 1, (draws, len(pairs)))))
    null = np.mean(np.abs(iso - theta_mid), axis=1)
    observed = float(np.mean([abs(folded(p[0]) - (p[3] + p[4]) / 2) for p in pairs]))
    return dict(n=len(pairs), mean_abs_diff=observed,
                mean_abs_diff_range=[float(np.percentile(obs, 16)),
                                     float(np.percentile(obs, 84))],
                p_isotropic=float(np.mean(null <= observed)),
                headline=len(pairs) >= 4)



# --- calibrate ---
import numpy as np



def astrometric(cadences, trials=24, seed=42):
    rng = np.random.default_rng(seed)
    rows_out = []
    for period in (300.0, 800.0, 1800.0, 3000.0, 6000.0):
        for amp in (0.2, 0.5, 1.5):
            hit = inc_ok = total = 0
            scores = []
            for k in range(trials):
                rows = np.array(cadences[k % len(cadences)], float)[:, :5].copy()
                m = AlongScan(rows)
                inc = float(np.degrees(np.arccos(rng.uniform(-1, 1))))
                ti = elements_to_thiele_innes(amp, inc, rng.uniform(0, 360),
                                             rng.uniform(0, 180))
                y = (m.base @ [1.0, -0.5, 2.0, -1.0, 0.7]
                     + m.orbit_cols(period, rng.uniform(0, 0.5),
                                    rng.uniform(0, 2 * np.pi)) @ np.array(ti)
                     + rng.normal(0, 1, len(rows)) * rows[:, 4])
                rows[:, 3] = y
                fit_m = AlongScan(rows)
                p, chi = fit_m.scan()
                best, _ = fit_m.peaks(p, chi, np.ptp(fit_m.t))
                fit = fit_m.kepler(best[0])
                total += 1
                scores.append(fit["score"])
                if abs(fit["period"] / period - 1) < 0.10:
                    hit += 1
                if abs(min(fit["inclination"], 180 - fit["inclination"])
                       - min(inc, 180 - inc)) < 15:
                    inc_ok += 1
            rows_out.append(dict(period=period, amp_mas=amp, trials=total,
                                 period_recovered=hit, inclination_recovered=inc_ok,
                                 score_median=float(np.median(scores))))
    # Null: no orbit at all, same cadences and errors.
    null = []
    for k in range(60):
        rows = np.array(cadences[k % len(cadences)], float)[:, :5].copy()
        m = AlongScan(rows)
        rows[:, 3] = (m.base @ [1.0, -0.5, 2.0, -1.0, 0.7]
                      + rng.normal(0, 1, len(rows)) * rows[:, 4])
        fit_m = AlongScan(rows)
        p, chi = fit_m.scan()
        best, _ = fit_m.peaks(p, chi, np.ptp(fit_m.t))
        null.append(fit_m.kepler(best[0])["score"])
    return rows_out, dict(trials=len(null), score_max=float(np.max(null)),
                          score_95=float(np.percentile(null, 95)))


def photometric(series, trials=16, seed=43):
    """series: list of (t, y, e) real cadences; signals replace the flux."""
    rng = np.random.default_rng(seed)
    out = []
    for kind in ("sinusoid", "eclipse"):
        for period in (0.3, 1.0, 3.0, 10.0):
            for amp in (0.02, 0.05, 0.15):
                hit = nominated = 0
                for k in range(trials):
                    t, _y, e = series[k % len(series)]
                    phase = rng.uniform(0, 1)
                    u = ((t / period) + phase) % 1
                    if kind == "sinusoid":
                        y = amp * np.cos(2 * np.pi * u)
                    else:
                        y = np.where(np.minimum(u, 1 - u) < 0.03, -amp, 0.0)
                    y = y + rng.normal(0, 1, len(t)) * e
                    r = search(t, y, e, flips=0)
                    if abs(r["period"] / period - 1) < 0.01 or abs(r["period"] / (period / 2) - 1) < 0.01:
                        hit += 1
                    if r["power"] >= 0.20:
                        nominated += 1
                out.append(dict(kind=kind, period=period, amp=amp, trials=trials,
                                period_recovered=hit, power_over_threshold=nominated))
    return out
