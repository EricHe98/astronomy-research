"""Independent red optical velocity test."""

import numpy as np
import pandas as pd
from obtain import C, stars
from orbit import projected, search, shuffled
from lines import TARGET


def vec(f):
    return np.fromstring(str(f)[1:-1], sep=",")


def stack():
    from astropy.time import Time

    a = pd.read_csv(C / "rvs.csv")
    b = pd.read_csv(C / "spectrum.csv")
    d = a.merge(b, on=["transit_id", "source_id"], validate="1:1")
    assert (
        len(a) == len(b) == len(d) == 35
        and d.rv_validity_flag.all()
        and not d.is_contaminated.any()
    )
    assert np.max(abs(d.obs_time_rv_x - d.obs_time_rv_y)) < 1e-6

    def row(r):
        f, e = vec(r.flux), vec(r.flux_error)
        if len(f) < 961:
            ix = vec(r["index"]).astype(int)
            assert len(ix) == len(f)
            v = np.full((2, 961), np.nan)
            v[:, ix] = [f, e]
            f, e = v
        return f, e

    ys = np.array([row(r) for _, r in d.iterrows()])
    times = Time(2455197.5 + d.obs_time_rv_x.values, format="jd", scale="tcb").tdb.jd
    return (
        np.c_[
            times,
            d.rad_vel_bary_corr,
            d.radial_velocity,
            d.radial_velocity_error,
            d.obs_time_rv_x,
        ],
        ys,
    )


def make():
    from extract import CK, template
    from scipy.ndimage import gaussian_filter1d

    m, y = stack()
    wave = 8460 + np.arange(961) * 0.25
    x = CK * np.log(wave)
    g = np.arange(int(x[0]) - 300, int(x[-1]) + 300)
    v = np.arange(-240, 241.0)
    t = np.array(
        [
            template(g, *p, 11.0, 150)
            for p in [(6600, 4.0, 20), (5500, 4.5, 12), (3900, 4.5, 6)]
        ]
    )
    d = []
    for a, b in y:
        k = np.isfinite(a + b) & (b > 0)
        f = np.interp(x, x[k], a[k])
        f -= gaussian_filter1d(f, 150 / 8.75)
        w = np.where(k & (wave > 8470) & (wave < 8690), 1 / b**2, 0)
        d.append([f, w])
    np.savez_compressed("red", meta=m, y=np.array(d), t=t.astype("f4"), x=x, g=g)


def bank(d):
    return np.array(
        [
            np.interp(d["x"][None, :] - np.arange(-240, 241.0)[:, None], d["g"], r)
            for r in d["t"]
        ]
    )


def at(t, v):
    j = int(np.floor(v))
    r = v - j
    return (1 - r) * t[240 + j] + r * t[241 + j]


def cross(d, mask=None, ka=48.0, vc=-10.0):
    m, t = d["meta"], bank(d)
    u = projected(m[:, 0], stars().loc[TARGET])
    z = []
    for (a, w), phase in zip(d["y"], u):
        v = -12.47 + ka * phase
        A = np.vstack([np.ones_like(a), at(t[0], v), at(t[1], vc)])
        # Fixed A and C tracks. Fit strengths per transit.
        if mask is not None:
            w = w * mask
        x = A * np.sqrt(w)
        y = a * np.sqrt(w)
        h = t[2] * np.sqrt(w)
        p = np.linalg.pinv(x @ x.T)
        R = h @ x.T
        z.append(
            [
                h @ y - R @ (p @ (x @ y)),
                np.sum(h * h, axis=1) - np.sum((R @ p) * R, axis=1),
            ]
        )
    return np.array(z).transpose(1, 0, 2), u


def stellar(d, add=True):
    from scipy.optimize import minimize

    m, t = d["meta"], bank(d)
    u = projected(m[:, 0], stars().loc[TARGET])

    def cost(a):
        z = 0.0
        for (y, w), p in zip(d["y"], u):
            x = np.array(
                [np.ones_like(y), at(t[0], a[0] + a[1] * p)]
                + ([at(t[1], a[2])] if add else [])
            )
            h = x @ (y * w)
            z += y @ (w * y) - h @ np.linalg.solve((x * w) @ x.T, h)
        return z

    r = minimize(cost, [-12, 47, -10] if add else [-12, 47], method="Powell", tol=1e-7)
    return np.r_[r.x, r.fun]


def run(d):
    m = d["meta"]
    c, u = cross(d)
    h = np.c_[np.ones(len(m)), u] / m[:, 3, None]
    print(
        "Single RVS",
        np.linalg.lstsq(h, m[:, 2] / m[:, 3], rcond=None)[0],
        np.sqrt(np.diag(np.linalg.inv(h.T @ h))),
    )
    print("Red A, A+C", stellar(d, False), stellar(d))
    ca = (
        np.min(
            abs(
                8460
                + np.arange(961)[:, None] * 0.25
                - np.array([8500.36, 8544.44, 8664.52])
            ),
            axis=1,
        )
        < 7.0
    )
    k = np.array([113.0])
    result = []
    for mask in (None, ca, ~ca):
        if mask is not None:
            c, u = cross(d, mask)
        s = shuffled(c, -12.47, u, k, n=1999, seed=45102)
        z = [search(c, -12.47, u, r)[1] for r in (k, -k, k * 0)]
        free = search(c, -12.47, u)
        r = np.r_[z, sum(s[1:] >= s[0] - 1e-8), free]
        print("Red B test, opposite, stationary, exceedances, free", r.round(4))
        result.append(r)
    return np.array(result)


def sensitivity(d):
    # Conditional response at fixed velocities.
    # Use the same template only as an optimistic scale check.
    m = d["meta"]
    u = projected(m[:, 0], stars().loc[TARGET])
    z, _ = cross(d)
    grid = np.array([113.0])
    from orbit import row_scores

    n, p = row_scores(z, -12.47, u, grid).sum(-1).ravel()
    print("Gaia line scale, unit-noise error", n / p, 1 / np.sqrt(p))
    out = []
    motion = bank(d)[2]
    for amp in [0.014, 0.03, 0.05, 0.10]:
        q = dict(d)
        q["y"] = d["y"].copy()
        q["y"][:, 0] += amp * np.stack([at(motion, -12.47 - 113 * f) for f in u])
        h, _ = cross(q)
        a = shuffled(h, -12.47, u, grid, seed=45102)
        out.append([amp, a[0], sum(a[1:] >= a[0]), search(h, -12.47, u)[0]])
    print(
        "Conditional Gaia injections (scale, score, exceedances, free K)",
        np.round(out, 4),
    )
    return np.array(out)
