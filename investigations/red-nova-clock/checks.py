"""Clock, node and mass diagnostics. Keep published and refitted solutions distinct."""

import numpy as np
import pandas as pd
from sky import ROOT, YEAR, LIGHT, M12, load, remove, visits, gain, rss
from timing import (
    light,
    delay,
    EPOCH,
    PERIOD,
    TMIN,
    predicted,
    fitlaw,
    history,
    unwrap,
    group_times,
)
from orbit import NSS, REF, tau, ltte, fitted
from scipy.optimize import minimize_scalar


def curve():
    g = light("kepler")
    r = []
    for j, h in g.groupby(np.floor((g.t - g.t.min()) / 24)):
        if len(h) > 250:
            r.append([h.t.mean(), *delay(h.t, h.flux)])
    return pd.DataFrame(r, columns="t s2 s4 s6 primary secondary amp".split())


def timed(t, v, model=NSS, m=2):
    t = np.asarray(t)
    x = np.vander((t - 700) / 700, m + 1)
    y = remove(x, v)
    z = remove(x, ltte(t, model))
    coef = (y @ z) / (z @ z)
    return dict(
        scale=coef,
        rho=np.corrcoef(y, z)[0, 1],
        null=rss(y),
        plus=rss(y - z),
        minus=rss(y + z),
        free=rss(y - coef * z),
        y=y,
        z=z,
    )


def eb_controls():
    d = pd.read_csv(ROOT / "comparison.csv.gz")
    out = []
    for k, h in d.groupby("kic"):
        if len(h) < 40:
            continue
        row = [k, len(h)]
        for j in (2, 4, 6):
            v = np.unwrap(h[f"s{j}"].to_numpy(), period=h.period.iloc[0] * 1440 / j)
            r = timed(h.t, v)
            row.extend(
                [
                    abs(r["rho"]),
                    r["scale"],
                    max(r["null"] - r["plus"], r["null"] - r["minus"]) / r["null"],
                ]
            )
        out.append(row)
    return pd.DataFrame(
        out, columns="kic n r2 scale2 g2 r4 scale4 g4 r6 scale6 g6".split()
    )


def joint_errors(t, y, m=2):
    # Assign each 24-day group to the nearest quarter midpoint. Delete entire time blocks for a slower stress.
    t = np.asarray(t)
    a = light("kepler")
    centers = a.groupby("id").t.mean().to_numpy()
    q = abs(t[:, None] - centers).argmin(axis=1)
    out = []
    for group in [q, q // 2, q // 3]:
        vals = []
        for i in np.unique(group):
            keep = group != i
            zz = timed(t[keep], y[keep], m=m)
            vals.append([zz["scale"], zz["null"] - zz["plus"]])
        v = np.asarray(vals)
        out.append(
            [
                len(v),
                np.sqrt(len(v) - 1) * np.std(v[:, 0]),
                v[:, 0].min(),
                v[:, 0].max(),
                min(v[:, 1]),
            ]
        )
    return np.asarray(out)


def nss_draws(n=2048):
    a = pd.read_csv(ROOT / "nss_two_body_orbit.csv").iloc[0]
    names = "ra dec parallax pmra pmdec semi_major_axis arg_periastron pos_ascending_node inclination eccentricity period t_periastron".split()
    sigma = np.array([a[k + "_error"] for k in names])
    assert a.bit_index == 8191 and a.solution_type == "Orbital"
    # Gaia upper triangle, column major = transposed lower, row major.
    triangle = np.eye(12)
    triangle[np.tril_indices(12, -1)] = np.fromstring(
        a.correlations.strip("()"), sep=","
    )
    cov = (triangle + triangle.T - np.eye(12)) * np.outer(sigma, sigma)
    noise = (
        np.random.default_rng(615816).normal(size=(n, 12)) @ np.linalg.cholesky(cov).T
    )
    take = [10, 9, 11, 5, 8, 6, 7, 2]
    central = a[[names[j] for j in take]].to_numpy(float)
    central[2] = tau(central[2] + REF)
    central[0] *= 1 - 1.550519768e-8
    assert np.allclose(central, NSS, atol=1e-6, rtol=0)
    eps = noise[:, take]
    eps[:, [0, 2]] *= 1 - 1.550519768e-8
    return central + eps


def physical(draws, third=0, mass=M12):
    p, e, t0, a, i, w, o, px = np.asarray(draws).T
    radius = a / px
    s = np.sin(np.deg2rad(i))
    delay = radius * s * LIGHT
    vel = delay * 60 * 2 * np.pi * 299792.458 / (p * 86400 * np.sqrt(1 - e**2))
    m = np.full_like(radius, 0.14)
    for _ in range(20):
        sep = ((mass + m) * (p / YEAR) ** 2) ** (1 / 3)
        m = (third + radius / sep) * (mass + m)
    return np.stack([1000 / px, radius, m, sep, delay, vel], axis=-1)


def blocks():
    d = visits(load("target"))
    b = fitted(d)[0]
    seasons = np.floor((d.mjd.to_numpy() - 51544) / YEAR)
    fits = []
    for v in np.unique(seasons):
        h = d[seasons != v]
        if len(h) == len(d):
            continue
        fits.append(fitted(h, b)[0])
    return np.array(fits)


def rv_curve(t, model=NSS):
    # t is BJD_TDB - 2455000. Finite symmetric difference in seconds/second.
    return (
        (ltte(t + 0.001, model) - ltte(t - 0.001, model)) * 299792.458 / (0.002 * 1440)
    )


def full_search(d):
    grid = 1 / np.linspace(1 / 3000, 1 / 100, 1200)
    vals = np.array([gain(d, p) for p in grid])
    i = vals.argmax()
    fit = minimize_scalar(
        lambda p: -gain(d, p), bounds=(grid[i + 1], grid[i - 1]), method="bounded"
    )
    return fit.x, -fit.fun


def local_match():
    # Does a different search through the clock data pick this neighborhood?
    k = curve()
    t = k.t.to_numpy()
    x = np.vander((t - 700) / 700, 3)
    periods = np.arange(200, 1100)

    def fit(p, y):
        a = 2 * np.pi * t / p
        z = np.c_[x, np.sin(a), np.cos(a)]
        b = np.linalg.lstsq(z, y, rcond=None)[0]
        return rss(y - z @ b), np.linalg.norm(b[-2:])

    out = []
    for key in ["s2", "s4", "s6", "primary", "secondary"]:
        y = k[key].to_numpy()
        best = min(periods, key=lambda p: fit(p, y)[0])
        out.append([best, fit(best, y)[1], fit(590, y)[1]])
    return np.array(out)


def rsens():
    r = pd.read_csv(ROOT / "rvs.csv")
    r = r[r.rv_validity_flag & ~r.is_contaminated]
    t = tau(r.obs_time_rv.to_numpy() + 55197) - 54999.5
    phase = 2 * np.pi * (t - EPOCH - predicted(t) / 1440) / PERIOD
    y = r.radial_velocity.to_numpy()
    z = rv_curve(t)
    out = []
    for n in (1, 2, 3):
        a = phase[:, None] * np.arange(1, n + 1)
        x = np.c_[np.ones(len(t)), np.sin(a), np.cos(a)]
        yy = remove(x, y)
        zz = remove(x, z)
        out.append(
            [
                len(y),
                np.std(yy),
                np.sqrt(rss(yy - zz) / len(yy)),
                np.sqrt(rss(yy + zz) / len(yy)),
                (yy @ zz) / (zz @ zz),
                np.sqrt(rss(yy) / (len(y) - x.shape[1]) / (zz @ zz)),
            ]
        )
    return np.asarray(out)


def phase_null(k, draws=720):
    # Stress an unrelated variation with the same orbital period. Allow both signs.
    q = np.column_stack([ltte(k.t + p) for p in np.arange(draws) * NSS[0] / draws])
    x = np.vander((k.t.to_numpy() - 700) / 700, 3)
    z = remove(x, q)
    out = []
    for key in ("s2", "s4", "s6"):
        y = remove(x, k[key].to_numpy())
        score = 2 * np.abs(y @ z) - rss(z)
        out.append([sum(score[1:] >= score[0]), max(score), score[0]])
    return np.array(out)


def epoch(top):
    return (np.datetime64(top) - np.datetime64("2000-01-01")).astype(int) - 3455.5


def delta_rv(par):
    return rv_curve(epoch("2028-04-18"), par) - rv_curve(epoch("2027-09-22"), par)


def timing_scatter(k):
    """Empirical scale floor for plotting single-window timing residuals."""
    residual = k["y"] - k["z"]
    return np.sqrt(np.mean(residual**2))


def recent():
    # First TESS sector is on the same branch as the last 2018 measurement.
    s = unwrap(group_times(light("tess")))
    assert abs(s.s2.iloc[0] - history().oc4.iloc[-1]) < TMIN / 4
    pairs = s.groupby(np.arange(len(s)) // 2).mean()
    pairs["forecast"] = predicted(s.t).reshape(-1, 2).mean(axis=1)
    pairs["residual"] = pairs.s2 - pairs.forecast
    return s, pairs


def methods(t):
    h = history()
    return np.array(
        [
            predicted(t, *fitlaw(h.t, h[k])[:2])
            for k in ["oc1", "oc2", "oc3", "oc4", "oc5"]
        ]
    )
