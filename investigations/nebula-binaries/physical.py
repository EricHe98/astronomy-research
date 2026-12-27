"""Companion masses from photocentre motion, and the alignment test.

The astrometric observable is the photocentre, so light from the companion
shrinks the wobble and a dark-companion assumption understates its mass.
Everything here therefore carries the G-band flux ratio explicitly:

    a_phot^3 / P^2 = M_total * |q/(1+q) - l/(1+l)|^3

with a_phot in AU, P in years, q = M2/M1 and l = F2/F1 in G.
"""

import numpy as np
from scipy.optimize import brentq


def mass_function(a_mas, parallax_mas, period_days):
    """(a/parallax)^3 / P^2 in solar masses; a/parallax is AU directly."""
    return (a_mas / parallax_mas) ** 3 / (period_days / 365.25) ** 2


def companion_mass(f_m, m1, flux_ratio=0.0):
    """M2 on the branch where the companion is the lighter source of motion.

    Returns nan when no mass ratio below 50 can produce the wobble at this
    flux ratio, which is itself a useful verdict on an orbit.
    """
    beta = flux_ratio / (1 + flux_ratio)

    def g(q):
        return m1 * (1 + q) * abs(q / (1 + q) - beta) ** 3 - f_m

    lo = beta / (1 - beta) if beta < 1 else 0.0  # q where motion vanishes
    grid = np.concatenate([[lo + 1e-9], np.logspace(-4, np.log10(50), 400)])
    grid = np.unique(grid[grid > lo])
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
    return out


def folded(inclination):
    i = np.asarray(inclination, float) % 360
    i = np.where(i > 180, 360 - i, i)
    return np.minimum(i, 180 - i)


def axis_angle(inc_deg, node_deg, theta_deg, pa_axis_deg):
    """Angle between the orbital normal and the nebula axis, both unsigned.

    The orbital normal follows from Gaia's own sky-offset equation, in
    east/north/away-from-observer coordinates, rather than from a folded
    inclination plus a guessed position angle. Astrometry leaves the node
    ambiguous by 180 degrees and the nebula axis has no arrow, so the final
    dot product is unsigned; both ambiguities cancel there.
    """
    # Gaia reports the node in 0-180 degrees; the other branch is the same
    # sky motion with omega shifted too, so canonicalise before using it.
    i = np.radians(np.asarray(inc_deg, float))
    o = np.radians(np.asarray(node_deg, float) % 180)
    a = np.array([np.sin(i) * np.cos(o), -np.sin(i) * np.sin(o), -np.cos(i)])
    th, p = np.radians(theta_deg), np.radians(pa_axis_deg)
    b = np.array([np.sin(th) * np.sin(p), np.sin(th) * np.cos(p), np.cos(th)])
    if a.ndim == 1 and b.ndim == 1:
        return float(np.degrees(np.arccos(np.clip(abs(a @ b), 0, 1))))
    a, b = np.broadcast_arrays(a, b)
    return np.degrees(np.arccos(np.clip(np.abs(np.sum(a * b, axis=0)), 0, 1)))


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
