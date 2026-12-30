"""Test a relaxed, spin-aligned Makemake against the 2011 silhouette."""

import numpy as np
from scipy.optimize import least_squares, brentq
from orbit import basis, orbit, plane, AU

# Ortiz et al. 2012 Table 1. Longitude E, latitude S, elevation m,
# UTC seconds from 01:36:00, 1-sigma timing errors. Same contacts
# may have multiple measurements at a single site.
sites = [
    ("NTT r", 0, (289, 15, 58.5), (29, 15, 31.8), 2345.4, -15.41, 43.51, 0.07, 0.08),
    ("NTT g", 0, (289, 15, 58.5), (29, 15, 31.8), 2345.4, -15.36, 43.66, 0.04, 0.07),
    ("TRAPPIST", 0, (289, 15, 38.2), (29, 15, 16.6), 2317.7, -13.18, 45.47, 1.6, 1.6),
    ("Paranal", 1, (289, 35, 50.1), (24, 37, 30.3), 2635.0, -14.0, 49.60, 0.35, 0.35),
    ("Armazones", 2, (289, 48, 13.6), (24, 35, 51.9), 2705.7, -13.70, 48.52, 1.1, 3.0),
    ("Harlingten", 3, (291, 49, 13.0), (22, 57, 12.2), 2305.0, -22.14, 43.56, 2.7, 3.1),
    ("ASH2", 3, (291, 49, 13.0), (22, 57, 12.2), 2305.0, -21.34, 41.16, 4.0, 2.0),
    (
        "Pico dos Dias",
        4,
        (314, 25, 2.5),
        (22, 32, 7.8),
        1810.0,
        -122.73,
        -58.92,
        1.6,
        2.2,
    ),
]
sec = np.array([v[-4:-2] for v in sites])
unc = np.array([v[-2:] for v in sites])
which = np.array([v[1] for v in sites])


def build():
    from geometry import row
    from astropy.coordinates import EarthLocation
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    mjd = Time("2011-04-23T01:36:00", scale="utc").mjd
    obs = row(mjd + np.array([-360.0, 0.0, 360.0]) / 86400)
    e, n, u = basis(obs[:, 2], obs[:, 3])
    proj = np.stack([e[1], n[1]])
    vel = (proj @ (u[2] - u[0])) * obs[1, 4] * AU / 720
    print("geometry", obs[1], vel, np.linalg.norm(vel))

    def angle(d):
        return d[0] + d[1] / 60 + d[2] / 3600

    station = []
    for s in sites:
        loc = EarthLocation.from_geodetic(angle(s[2]), -angle(s[3]), s[4])
        pos, speed = loc.get_gcrs_posvel(Time(mjd + 15 / 86400, format="mjd"))
        station.append(
            np.r_[
                proj @ pos.xyz.to_value("km"), proj @ speed.xyz.to_value("km/s") - vel
            ]
        )
    np.savez("occult.npz", observer=obs, vel=vel, station=station)


def view(v):
    with np.load("occult.npz") as a:
        obs = a["observer"]
        st = a["station"]
    e, n, u = basis(obs[1, 2], obs[1, 3])
    pole = np.cross(*plane(v[3], v[4]))
    c = u @ pole
    pa = np.arctan2(e @ pole, n @ pole)
    return pa, c, st


def gm(v):
    return 4 * np.pi**2 * v[0] ** 3 / (v[1] * 86400) ** 2


def flatten(a, period, mu):
    # Maclaurin equilibrium of a homogeneous spheroid with equatorial
    # radius a, polar radius a*sqrt(1-e**2). Hold mass fixed, not density.
    if not period:
        return 0.0
    eta = (2 * np.pi / (period * 3600)) ** 2 * a**3 / mu

    def fun(e):
        return (
            1.5 * ((3 - 2 * e * e) * np.arcsin(e) - 3 * e * np.sqrt(1 - e * e)) / e**3
            - eta
        )

    root = brentq(fun, 0.0001, 0.94)
    return 1 - np.sqrt(1 - root**2)


def model(params, pa, c, st, period, mu, factor=1.0):
    x, y, r = params[:3]
    flat = params[3] if len(params) > 3 else flatten(r, period, mu) * factor
    b = r * np.sqrt(c * c + (1 - c * c) * (1 - flat) ** 2)
    w = np.array([[np.cos(pa), -np.sin(pa)], [np.sin(pa), np.cos(pa)]]) / np.array(
        [[r], [b]]
    )
    xy = (st[:, :2] - [x, y]) @ w.T
    du = st[:, 2:] @ w.T
    aa = np.sum(du**2, axis=1)
    mid = -np.sum(xy * du, axis=1) / aa
    half = np.sqrt(np.maximum(mid**2 + (1 - np.sum(xy**2, axis=1)) / aa, 0.0))
    return mid[:, None] + half[:, None] * [-1, 1] + 15


def fit(v, period=0, floor=5, angle=0, duration=False, drop=-1, factor=1.0, y=sec):
    pa, c, st = view(v)
    idx = which != drop
    p = st[:, :2] + (y.mean(1)[:, None] - 15) * st[:, 2:]
    start = [*np.mean(p, axis=0), 715.0]
    if period is None:
        start.append(0.02)
    sigma = np.hypot(unc, 0.01)
    # Same limb patch and telescope clock are shared within site. The
    # correlated term does not shrink when averaging the NTT channels.
    z = which[idx]
    w = (z[:, None] == z[None, :]) * (floor / np.linalg.norm(st[0, 2:])) ** 2
    cov = np.diag(sigma[idx].ravel() ** 2) + np.kron(w, np.eye(2))
    if duration:
        T = np.kron(np.eye(idx.sum()), [[-1.0, 1.0]])
        cov = T @ cov @ T.T
    whitener = np.linalg.inv(np.linalg.cholesky(cov))

    def fun(a):
        m = (model(a, pa + np.deg2rad(angle), c, st, period, gm(v), factor) - y)[idx]
        return whitener @ (np.diff(m, axis=1) if duration else m).ravel()

    lo, hi = np.array([*start[:2]]) - 2000, np.array([*start[:2]]) + 2000
    bounds = (
        ([*lo, 600], [*hi, 890])
        if period is not None
        else ([*lo, 600, -0.25], [*hi, 890, 0.25])
    )
    f = least_squares(fun, start, bounds=bounds)
    assert f.success
    return f.x, np.sqrt(np.diag(np.linalg.pinv(f.jac.T @ f.jac))), f.fun @ f.fun


if __name__ == "__main__":
    build()


def simulations(v, n=128):
    # Shared endpoint displacements within each site and independent timing errors.
    # Compare two spin hypotheses at their best-fit sizes and observed geometry.
    rng = np.random.default_rng(20110423)
    pa, c, st = view(v)
    out = []
    periods = (22.8266, 11.4133)
    for p in periods:
        truth = model(fit(v, p)[0], pa, c, st, p, gm(v))
        diff = []
        for j in range(n):
            y = (
                truth
                + rng.normal(size=sec.shape) * np.hypot(unc, 0.01)
                + rng.normal(size=(5, 2))[which] * 5 / np.linalg.norm(st[0, 2:])
            )
            good, bad = [fit(v, q, y=y)[2] for q in (p, periods[1 - periods.index(p)])]
            diff.append(bad - good)
        out.append(
            [np.median(diff), sum(x > 0 for x in diff), sum(x >= 9 for x in diff)]
        )
    return np.array(out)


def shape(v, period, floor=5, **kw):
    mu = gm(v)
    a, e, cost = fit(v, period, floor, **kw)
    r = a[2]
    b = r * (1 - flatten(r, period, mu) * kw.get("factor", 1))
    density = mu / (6.67430e-11 * 4 * np.pi * r * r * b / 3) / 1000
    return np.array([r, e[2], b, density, cost])
