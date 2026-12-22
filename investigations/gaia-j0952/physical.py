"""Conditional models of the orbit. No component masses are measured here."""

import json

import numpy as np
import pandas as pd
from astropy.constants import GM_sun, R_sun, c, pc
from scipy.special import logsumexp
from scipy.stats import qmc

from archive import DAY, P, series, target
from clock import distances, measured, seal

E, PER, PDOT = seal["epoch"]
G = GM_sun.value
R = R_sun.value
C = c.value
YEAR = 365.25 * DAY
K = 96.0 / 5.0 * (2 * np.pi) ** (8.0 / 3.0)
SD = 0.37e-12


def shrink(chirp, p):
    return -K * (G * chirp / C**3 / p) ** (5.0 / 3.0)


def radius(mass):
    return 0.0112 * R * np.sqrt((1.44 / mass) ** (2.0 / 3.0) - (mass / 1.44) ** (2.0 / 3.0))


def quantities():
    out = {}
    for mult in [1, 2]:
        p = mult * PER
        dp = mult * PDOT
        chirp = p / (G / C**3) * (abs(dp) / K) ** 0.6
        m = 2.0**0.2 * chirp
        a = (G * 2 * m * (p / (2 * np.pi)) ** 2) ** (1.0 / 3.0)
        v = 2.0 * np.pi * a / p
        # h_0 convention in which a face-on circular source has h+ = h0 cos(phi).
        h = (
            4
            * (G * chirp) ** (5.0 / 3.0)
            * (2 * np.pi / p) ** (2.0 / 3.0)
            / (C**4 * (1000 / 1.301927) * pc.value)
        )
        out[str(mult)] = dict(
            p=p,
            dp=dp,
            msyr=dp * YEAR * 1000.0,
            sd_msyr=SD * mult * YEAR * 1000.0,
            f_mHz=2000.0 / p,
            chirp=chirp,
            sd_chirp=0.6 * SD / abs(PDOT) * chirp,
            equal_mass=m,
            sep_km=a / 1000.0,
            speed_kms=v / 1000.0,
            equal_cold_radius_km=radius(m) / 1000.0,
            equal_central_duration=p / np.pi * np.arcsin(min(1.0, 2 * radius(m) / a)),
            h0=h,
            point_yr=3 * p / 8.0 / abs(dp) / YEAR,
        )
    return out


def area(d, x, y):
    # Optical depth of a circular occultor at projected separation d.
    z = np.maximum(abs(x - y), np.minimum(x + y, d)).clip(1.0e-9)
    a = (z * z + x * x - y * y) / 2.0 / z
    u = x * x * np.arccos(np.clip(a / x, -1.0, 1.0))
    v = y * y * np.arccos(np.clip((z - a) / y, -1.0, 1.0))
    return np.where(
        d >= x + y,
        0.0,
        np.where(
            d <= abs(x - y),
            np.pi * np.minimum(x, y) ** 2,
            u + v - z * np.sqrt(np.clip(x * x - a * a, 0.0, None)),
        ),
    )


def fold(q, mult):
    # Compress the weighted quadratic loss exactly on a rounded half-second
    # grid. This works because all rays at a given folded time have the same
    # model flux. Use the same data and weights for both period hypotheses.
    d, k = distances(q.t.to_numpy(), E, PER, PDOT)
    a = abs(d)
    other = k % 2 == 1
    if mult == 1:
        other = a > PER / 4.0
        a = np.where(other, PER / 2.0 - a, a)
    j = np.rint(2.0 * a).astype(int) + 500 * other
    w0 = 1.0 / (q.error.to_numpy() ** 2 + 0.035**2)
    # Charge the entire average visit correlation at 0.08, an extra
    # variance factor up to 1.64, then fit an overall background analytically.
    w = w0 / (1 + 0.08 * (q.groupby("visit").t.transform("size").to_numpy() - 1))
    y = q.loss.to_numpy()
    y = y - np.average(y, weights=w)
    ww = np.bincount(j, w)
    wy = np.bincount(j, w * y)
    i = np.flatnonzero(ww)
    return (i % 500) / 2.0, i >= 500, ww[i], wy[i]


def draws(u, mult):
    # Draws are conditional on eclipsing geometry, without an occurrence
    # prior. Fraction of the light in each star is free, independent of mass.
    p = PER * mult
    m = 0.13 + 1.07 * u[:, 0]
    n = 0.13 + 1.07 * u[:, 1]
    x = radius(m) * (1.0 + u[:, 2] * np.where(m < 0.35, 0.65, 0.22))
    y = radius(n) * (1.0 + u[:, 3] * np.where(n < 0.35, 0.65, 0.22))
    a = (G * (m + n) * (p / (2 * np.pi)) ** 2) ** (1.0 / 3.0)

    def roche(q):
        return a * 0.49 * q ** (2.0 / 3.0) / (0.6 * q ** (2.0 / 3.0) + np.log1p(q ** (1.0 / 3.0)))

    good = (x < roche(m / n)) & (y < roche(n / m))
    chirp = (m * n) ** 0.6 / (m + n) ** 0.2
    dp = shrink(chirp, p) / mult
    return pd.DataFrame(
        dict(
            m=m,
            n=n,
            x=x / a,
            y=y / a,
            a=a,
            cosi=(x + y) / a * u[:, 4],
            light=u[:, 5],
            chirp=chirp,
            dp=dp,
            valid=good,
        )
    )


def geometry(q, z, mult):
    d, odd, w, v = fold(q, mult)
    a, b = np.polynomial.legendre.leggauss(3)
    phase = 2.0 * np.pi * (d[:, None] + 2.21 * a) / (mult * PER)
    sin2 = np.sin(phase) ** 2
    out = []
    for j in range(0, len(z), 256):
        g = z.iloc[j : j + 256]
        x, y, c0, f = [g[k].to_numpy()[:, None] for k in ["x", "y", "cosi", "light"]]
        # Full projected circular motion. Integrate over 4.42 seconds.
        disk = np.zeros((len(g), len(d)))
        for k in range(3):
            dist = np.sqrt(sin2[:, k] + c0**2 * (1.0 - sin2[:, k]))
            disk += 0.5 * b[k] * area(dist, x, y)
        loss = disk * np.where(odd, (1 - f) / y**2, f / x**2) / np.pi
        # Baseline-marginalized Gaussian log likelihood relative to a flat star.
        out.append(loss @ v - 0.5 * ((loss**2) @ w - (loss @ w) ** 2 / w.sum()))
    return np.concatenate(out)


def summarize(x, logl):
    w = np.exp(logl - logsumexp(logl))

    def quant(v):
        o = np.argsort(v)
        return np.interp([0.16, 0.5, 0.84], np.cumsum(w[o]), np.asarray(v)[o]).tolist()

    return dict(
        ess=1.0 / (w @ w),
        chirp=quant(x.chirp.to_numpy()),
        separation_m=quant(x.a.to_numpy()),
        msmall=quant(np.minimum(x.m, x.n).to_numpy()),
        mlarge=quant(np.maximum(x.m, x.n).to_numpy()),
        logZ=logsumexp(logl) - np.log(len(x)),
    )


def log_density(x, sigma):
    return -0.5 * (x / sigma) ** 2 - np.log(sigma * np.sqrt(2 * np.pi))


def score(mult, bits=17, seed=379121):
    q = measured(series(target()))
    u = qmc.Sobol(d=6, scramble=True, seed=seed).random_base2(bits)
    z = draws(u, mult)
    z = z[z.valid].reset_index(drop=True)
    shape = geometry(q, z, mult)
    # Include 10% uncertainty in a pure radiation prediction, enclosing
    # variations in tidal coupling in a stress test, not a measured prior.
    spread = np.hypot(0.10 * z.dp.to_numpy(), SD)
    delta = PDOT - z.dp.to_numpy()
    direct = log_density(delta, spread)
    # Additional line-of-sight acceleration with zero mean and a scale large
    # enough to explain all the timing drift. The same nuisance is allowed
    # under either period. A long outer orbit can have little measurable jerk.
    extra = log_density(delta, np.hypot(spread, PER * 6.0e-6 / C))
    out = {"detached": len(z), "draws": len(u)}
    for name, ll in [
        ("shape", shape),
        ("isolated", shape + direct),
        ("acceleration", shape + extra),
        ("broad", 0.5 * shape + direct),
        ("broad_accel", 0.5 * shape + extra),
    ]:
        out[name] = summarize(z, ll)
    return out


def weights(one, two, prior2, accel, broad=False):
    a = "broad" if broad else "isolated"
    b = "broad_accel" if broad else "acceleration"
    cell = {}
    for m, v, p in [(1, one, 1 - prior2), (2, two, prior2)]:
        for i, prob in [(a, 1 - accel), (b, accel)]:
            cell[str(m) + "_" + i] = np.log(p * prob) + v[i]["logZ"]
    norm = logsumexp(list(cell.values()))
    return {k: np.exp(x - norm) for k, x in cell.items()}


def run(repeat=False):
    output = {"derived": quantities()}
    for m in [1, 2]:
        x = score(m, 18, 82461) if repeat else score(m)
        output[str(m)] = x
        print(m, x["detached"])
        for k in ["shape", "isolated", "acceleration", "broad", "broad_accel"]:
            print(
                k,
                round(x[k]["logZ"], 2),
                "ESS",
                round(x[k]["ess"], 1),
                "chirp",
                np.round(x[k]["chirp"], 3),
                flush=True,
            )
    for label, p, acc, broad in [("neutral", 0.5, 0.1, False), ("skeptical", 0.01, 0.5, True)]:
        output[label] = weights(output["1"], output["2"], p, acc, broad)
        print(label, output[label], flush=True)
    (P / ("repeat.json" if repeat else "physical.json")).write_text(json.dumps(output, indent=2))


def integrated(q, z, mult, order=5):
    """Integrate the linear light fraction analytically, with the same uniform prior.

    At fixed radii and inclination, loss = b + f*a. After removing a
    constant, the log likelihood ratio is C + B*f - A*f*f/2. Use log CDF
    differences in either tail. Half precision here means double variance.
    """
    from scipy.special import log_ndtr

    d, odd, w, v = fold(q, mult)
    grid, wt = np.polynomial.legendre.leggauss(order)
    s = np.sin(2 * np.pi * (d[:, None] + 2.21 * grid) / (mult * PER)) ** 2
    minimum = s.min(axis=1)
    chunks = []
    for i in range(0, len(z), 512):
        batch = z.iloc[i : i + 512]
        x, y, ci = [batch[k].to_numpy()[:, None] for k in ("x", "y", "cosi")]
        active = minimum <= np.max((x + y) ** 2)
        phase = s[active]
        wd, vd = w[active], v[active]
        disk = np.zeros((len(x), len(wd)))
        for j, weight in enumerate(wt):
            r = np.sqrt(phase[:, j] + ci**2 * (1 - phase[:, j]))
            live = np.nonzero(r < x + y)
            disk[live] += weight / (2 * np.pi) * area(r[live], x[live[0], 0], y[live[0], 0])
        b = disk * odd[active] / y**2
        a = disk * (~odd[active]) / x**2 - b

        def dot(l, r):
            return (l * r) @ wd - (l @ wd) * (r @ wd) / w.sum()

        A = dot(a, a)
        B = a @ vd - dot(a, b)
        C0 = b @ vd - 0.5 * dot(b, b)

        def marginal(power):
            # Near a tangent eclipse A and B may both vanish.
            out = power * C0
            good = A > 1.0e-8
            t = np.sqrt(power * A[good])
            u = power * B[good] / t
            hi = np.maximum(u, t - u)
            lo = hi - t
            xhi, xlo = log_ndtr(hi), log_ndtr(lo)
            # For positive lo evaluate survival probabilities instead.
            tail = lo > 0
            xhi[tail], xlo[tail] = log_ndtr(-lo[tail]), log_ndtr(-hi[tail])
            out[good] += (
                0.5 * u * u
                + 0.5 * np.log(2 * np.pi)
                - np.log(t)
                + xhi
                + np.log(-np.expm1(xlo - xhi))
            )
            out[~good] += power * (0.5 * B[~good] - A[~good] / 6)
            return out

        chunks.append(np.stack([marginal(1.0), marginal(0.5)]))
    return np.hstack(chunks)


def converge(bits=18, count=4, order=5):
    """Independent randomized quadratures. Integrate over the same physical priors."""
    runs = []
    q = measured(series(target()))
    for j in range(count):
        results = {}
        seed = 70201 + 137 * j
        for mult in (1, 2):
            u = qmc.Sobol(d=6, scramble=True, seed=seed + mult).random_base2(bits)
            # Half the short-period proposals concentrate on low chirp masses.
            # Correct by the full mixture density, before conditioning on detachment.
            if mult == 1:
                focused = u[:, 5] < 0.5
                u[focused, 0] *= 0.08 / 1.07
                u[focused, 1] = (0.10 + 0.45 * u[focused, 1]) / 1.07
                flip = u[:, 5] < 0.25
                u[flip, :2] = u[flip, :2][:, ::-1]
            z = draws(u, mult)
            z = z[z.valid].reset_index(drop=True)
            small, large = np.minimum(z.m, z.n), np.maximum(z.m, z.n)
            within = (small < 0.21) & (large >= 0.23) & (large < 0.68)
            density = (
                0.5 + within.to_numpy() * 0.25 * 1.07**2 / (0.08 * 0.45)
                if mult == 1
                else np.ones(len(z))
            )
            offset = -np.log(density)
            shape, broad = integrated(q, z, mult, order)
            spread = np.hypot(0.10 * z.dp.to_numpy(), SD)
            delta = PDOT - z.dp.to_numpy()
            direct = log_density(delta, spread)
            accel = log_density(delta, np.hypot(spread, PER * 6.0e-6 / C))
            cells = {}
            for name, score0 in dict(
                shape=shape,
                isolated=shape + direct,
                acceleration=shape + accel,
                broad=broad + direct,
                broad_accel=broad + accel,
            ).items():
                logw = score0 + offset
                assert np.isfinite(logw).all()
                cells[name] = dict(
                    logZ=logsumexp(logw) - logsumexp(offset),
                    ess=np.exp(2 * logsumexp(logw) - logsumexp(2 * logw)),
                )
            results[str(mult)] = cells
        for label, prob, acc, broad in [
            ("neutral", 0.5, 0.1, False),
            ("skeptical", 0.01, 0.5, True),
        ]:
            x = weights(results["1"], results["2"], prob, acc, broad)
            results[label] = sum(v for k, v in x.items() if k.startswith("2_"))
        print(seed, results["neutral"], results["skeptical"], results["1"]["isolated"], flush=True)
        runs.append(dict(seed=seed, n=2**bits, order=order, **results))
    (P / "convergence.json").write_text(json.dumps(runs, indent=2))


def check_integral():
    """Validate the analytic light-fraction integral against direct flux quadrature."""
    q = measured(series(target()))
    nodes, w = np.polynomial.legendre.leggauss(256)
    for mult in (1, 2):
        u = qmc.Sobol(d=6, scramble=True, seed=4242 + mult).random_base2(8)
        table = draws(u, mult)
        z = table[table.valid].iloc[:64].reset_index(drop=True)
        assert len(z) == 64
        analytic = integrated(q, z, mult, order=3)
        expanded = z.loc[z.index.repeat(len(nodes))].copy()
        expanded["light"] = np.tile((nodes + 1) / 2, len(z))
        ll = geometry(q, expanded, mult).reshape(len(z), -1)
        for j, power in enumerate((1.0, 0.5)):
            direct = logsumexp(ll * power + np.log(w / 2), axis=1)
            error = np.max(np.abs(direct - analytic[j]))
            print("Light integral", mult, power, len(z), "max log error", error)
            assert error < 1.0e-7


def atmospheres():
    from hashlib import sha256

    import requests
    from scipy.interpolate import RegularGridInterpolator

    grids = {}
    for kind, digest in [
        ("DA", "85017c5d59255aa81d378b7e7ad32b8c3345bc07b3e01a5ced4dadcc97fa342b"),
        ("DB", "8d4f097f18fe2fd20180b537e8c302df5a27be639b5d47cb5af6282e9f6dabb7"),
    ]:
        path = P / f"flux-{kind}.txt"
        if not path.exists():
            res = requests.get(
                "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_" + kind,
                timeout=75,
            )
            res.raise_for_status()
            assert sha256(res.content).hexdigest() == digest
            path.write_bytes(res.content)
        assert sha256(path.read_bytes()).hexdigest() == digest
        table = np.loadtxt(path, skiprows=2)
        temp, gravity = np.unique(table[:, 0]), np.unique(table[:, 1])
        grid = table.reshape(len(gravity), len(temp), -1)
        assert np.all(grid[:, :, 0] == temp) and np.all(grid[:, :, 1] == gravity[:, None])
        # M/Msun, Gaia EDR3, presumed SkyMapper g,r in uvgriz (also omit
        # these in a separate fit), GALEX FUV, cooling time in years.
        grids[kind] = RegularGridInterpolator(
            (gravity, np.log10(temp)), grid[:, :, [2, 38, 39, 40, 45, 46, 41, 49]]
        )
    return grids


def photometric_test(q, grids, mult, kind, gr, seed, fixed=None, sky=True):
    from scipy.optimize import differential_evolution

    # Frozen timing, five-node exposure integration, same error model as fold().
    d, odd, w, v = fold(q, mult)
    period = mult * PER
    grid, wt = np.polynomial.legendre.leggauss(5)
    phase = np.sin(2 * np.pi * (d[:, None] + 2.21 * grid) / period) ** 2
    # Large separations cannot eclipse a detached system.
    sel = np.min(phase, axis=1) < 0.85**2
    use = phase[sel]

    def lobe(mu):
        return 0.49 * mu ** (2 / 3) / (0.6 * mu ** (2 / 3) + np.log1p(mu ** (1 / 3)))

    def evaluate(params, full=False):
        g1, t1, g2, t2, impact, parallax, ebv = np.atleast_2d(params).T
        if fixed is not None:
            ebv = np.full_like(ebv, fixed)
        # Use the interpolated table mass and gravity to infer each physical radius.
        star1 = grids[kind[0]]((g1, t1))
        star2 = grids[kind[1]]((g2, t2))
        m, n = star1[:, 0], star2[:, 0]
        a = (G * (m + n) * (period / (2 * np.pi)) ** 2) ** (1 / 3)
        x, y = np.sqrt(G * m * 100 / 10**g1) / a, np.sqrt(G * n * 100 / 10**g2) / a
        c0 = impact * (x + y)
        chirp = (m * n) ** 0.6 / (m + n) ** 0.2
        dp = shrink(chirp, period) / mult
        ratio = np.maximum(x / lobe(m / n), y / lobe(n / m))
        f1 = 10 ** (-0.4 * star1[:, 1:7])
        f2 = 10 ** (-0.4 * star2[:, 1:7])
        share = f1 / (f1 + f2)
        ext = np.array([0.835 * 3.1, 1.139 * 3.1, 0.650 * 3.1, 2.986 / 0.86, 2.288 / 0.86, 8.0])
        apparent = (
            -2.5 * np.log10(f1 + f2) + 5 * np.log10(100 / parallax[:, None]) + ext * ebv[:, None]
        )
        # Approximate mean eclipse loss in the survey means, absorbed within floors.
        apparent[:, :3] += 0.02
        r = (apparent[:, :5] - [19.980484, 20.015228, 20.062353, 19.81464, 20.110903]) / [
            0.05,
            0.07,
            0.09,
            0.10,
            0.08,
        ]
        if not sky:
            r = r[:, :3]
        colors = (r**2).sum(axis=1) + ((parallax - 1.301927) / 0.26) ** 2
        clock = ((dp - PDOT) / np.hypot(SD, 0.10 * dp)) ** 2
        disk = np.zeros((len(x), use.shape[0]))
        for j, weight in enumerate(wt):
            dist = np.sqrt(use[:, j] + c0[:, None] ** 2 * (1 - use[:, j]))
            i, k = np.nonzero(dist < (x + y)[:, None])
            disk[i, k] += weight / (2 * np.pi) * area(dist[i, k], x[i], y[i])
        loss = disk * np.where(
            odd[sel], (1 - share[:, 0:1]) / y[:, None] ** 2, share[:, 0:1] / x[:, None] ** 2
        )
        gain = 2 * (loss @ v[sel]) - (loss**2 @ w[sel]) + (loss @ w[sel]) ** 2 / w.sum()
        # A residual cost for examples, never a likelihood ratio between populations.
        score = colors - gain + gr * clock
        valid = (ratio < 1) & (np.maximum(star1[:, -1], star2[:, -1]) < 13.8e9)
        if full:
            return dict(
                separation_km=a[0] / 1000,
                mass=[m[0], n[0]],
                T=[10 ** t1[0], 10 ** t2[0]],
                gravity=[g1[0], g2[0]],
                radii_km=[x[0] * a[0] / 1e3, y[0] * a[0] / 1e3],
                lobe=ratio[0],
                maximum_age=1e-9 * max(star1[0, -1], star2[0, -1]),
                angle_deg=np.rad2deg(np.arccos(c0[0])),
                ebv=ebv[0],
                parallax=parallax[0],
                fraction=share[0].tolist(),
                apparent=apparent[0].tolist(),
                shape_gain=gain[0],
                brightness=colors[0],
                dp=dp[0],
                drift_cost=clock[0],
                total=score[0],
                physical=bool(valid[0]),
            )
        return np.where(valid, score, 1e4 + ratio)

    # Column order is (log g, log T) for each star, then impact, parallax, E(B-V).
    bounds = [(7, 9), (np.log10(4000), np.log10(60000))] * 2 + [(0, 1), (0.4, 2.4), (0, 0.1806)]
    res = differential_evolution(
        lambda x: evaluate(x.T),
        bounds,
        seed=seed,
        vectorized=True,
        updating="deferred",
        popsize=12,
        polish=True,
        tol=1e-6,
        maxiter=250,
    )
    fit = evaluate(res.x, True)
    assert fit["physical"]
    fit["converged"] = bool(res.success)
    return fit


def waves(q, mult, cut):
    """Fit phase harmonics away from both conjunctions. Positive beaming toward us."""
    dt, k = distances(q.t.to_numpy(), E, PER, PDOT)
    period = PER * mult
    phase = 2 * np.pi * (dt / PER + k % mult) / mult
    out = np.abs(dt) > cut
    if mult == 1:
        out &= np.abs(dt) < PER / 2 - cut
    # Exposure averaging of sines and cosines. Positive loss at conjunction.
    one, two = np.sinc(q.dt.to_numpy() / period), np.sinc(2 * q.dt.to_numpy() / period)
    X = np.column_stack(
        [
            np.ones(len(q)),
            one * np.cos(phase),
            -one * np.sin(phase),
            two * np.cos(2 * phase),
            two * np.sin(2 * phase),
        ]
    )[out]
    t = q.t.to_numpy()
    group = np.cumsum(np.r_[True, np.diff(t) > 5 * DAY])[out]
    season = np.floor(t / (DAY * 182.625))[out]
    w = (
        1 / (q.error**2 + 0.035**2) / (1 + 0.08 * (q.groupby("visit").t.transform("size") - 1))
    ).to_numpy()[out]
    y = q.loss.to_numpy()[out]

    def fit(keep):
        a = X[keep]
        h = a.T * w[keep]
        cov = np.linalg.inv(h @ a)
        return cov @ (h @ y[keep]), np.sqrt(np.diag(cov))

    beta, err = fit(group > 0)

    def delete(labels):
        omitted = np.stack([fit(labels != v)[0] for v in np.unique(labels)])
        return np.sqrt(len(omitted) - 1) * omitted.std(axis=0)

    block, half = delete(group), delete(season)
    return dict(
        mult=mult,
        cut=cut,
        n=int(out.sum()),
        visits=int(q.visit[out].nunique()),
        groups=len(np.unique(group)),
        seasons=len(np.unique(season)),
        fit=beta.tolist(),
        formal=err.tolist(),
        block=block.tolist(),
        season=half.tolist(),
        error=np.maximum.reduce([err, block, half]).tolist(),
    )


def consequences(s, z):
    """Approximate additional signatures, without refitting the dip times."""
    from astropy.constants import au

    m, n = s["mass"]
    a = s["separation_km"] * 1000
    inc = np.deg2rad(s["angle_deg"])
    x, y = np.array(s["radii_km"]) * 1000 / a
    period = PER * s["mult"]
    f = s["fraction"][0]
    speed = 2 * np.pi * a * np.sin(inc) / period
    vel = np.array([n, m]) * speed / (m + n)
    # Blackbody logarithmic slope at 600 nm. Broad-band response is approximate.
    h = 1.438777e-2 / (600e-9 * np.array(s["T"]))
    b1, b2 = h / (-np.expm1(-h)) * vel / C
    beam = f * b1 - (1 - f) * b2
    tide = (f * n / m * x**3 + (1 - f) * m / n * y**3) * np.sin(inc) ** 2
    # Maximum integrated FUV loss anywhere in one 109 s visit.
    phase = 2 * np.pi * np.arange(32768) / 32768
    sep = np.hypot(np.sin(phase), np.cos(inc) * np.cos(phase))
    h = s["fraction"][-1]
    profile = area(sep, x, y) / np.pi * np.where(np.cos(phase) > 0, h / x**2, (1 - h) / y**2)
    length = round(len(profile) * 109 / period)
    cs = np.r_[0, np.cumsum(np.r_[profile, profile[:length]])]
    delta = -2.5 * np.log10(1 - np.max(cs[length:] - cs[:-length]) / length)
    # Compare delays after a common free epoch and slope, outer conjunction at epoch.
    t = z.k.to_numpy() * PER
    obs = z.oc.to_numpy()
    w = 1 / np.hypot(1.0, 0.5 * (z.hi - z.lo).to_numpy())
    acc = (PDOT - s["dp"]) * C / PER
    rms = []
    for mass in [0.1, 0.5, 1.0]:
        outer = np.sqrt(G * mass / abs(acc))
        omega = np.sqrt(G * (m + n + mass) / outer**3)
        delay = (
            0.5 * s["dp"] / PER * t * t + 2 * acc / (omega**2 * C) * np.sin(0.5 * omega * t) ** 2
        )
        r = obs - delay
        r -= np.polyval(np.polyfit(t / DAY, r, 1, w=w), t / DAY)
        rms.append(
            [
                mass,
                outer / au.value,
                2 * np.pi / omega / YEAR,
                np.sqrt(np.average(r**2, weights=w * w)),
            ]
        )
    return dict(
        speed_kms=(vel / 1000).tolist(),
        beaming=beam,
        tide_scale=tide,
        fuv_max_mag_loss=delta,
        acceleration=acc,
        outer=rms,
    )


def atmosphere_runs():
    """Feasibility examples only. Multiband constraints never set the clock."""
    q = measured(series(target()))
    grids = atmospheres()
    solutions = []
    for av, sky in [(0.25, True), (0.22, True), (0.37, True), (None, True), (0.25, False)]:
        for mult in [1, 2]:
            for gr in [False, True]:
                for kind in [("DA", "DA"), ("DA", "DB"), ("DB", "DA"), ("DB", "DB")]:
                    runs = [
                        photometric_test(
                            q, grids, mult, kind, gr, seed, None if av is None else av / 3.1, sky
                        )
                        for seed in (381, 762, 1143)
                    ]
                    fit = min(runs, key=lambda x: x["total"])
                    row = dict(
                        av=av,
                        skymapper=sky,
                        mult=mult,
                        drift=gr,
                        atmospheres=list(kind),
                        objectives=[x["total"] for x in runs],
                        converged_seeds=[x["converged"] for x in runs],
                        **fit,
                    )
                    solutions.append(row)
                    print(
                        av,
                        mult,
                        gr,
                        kind,
                        round(fit["total"], 3),
                        round(fit["apparent"][-1], 3),
                        flush=True,
                    )
    return solutions


def ultraviolet():
    """Far-UV counts at a fixed sky position and surrounding apertures. No phase fit."""
    from hashlib import sha256

    import requests
    from astropy.io import fits
    from astropy.wcs import WCS

    from archive import DEC, RA

    base = "https://galex.stsci.edu/data/GR6/pipe/02-vsn/50438-AIS_438/d/01-main/0001-img/07-try/"
    digests = {
        "cnt": "9eb340ed1fc131b91abe501606d54203e7fd142ee8b086b4f0fc5d3bc65fe4c1",
        "rrhr": "9f4bdbaae4fb0a9c7a081cc4a88c3d3655f57ade9042fee0d24fb0a67e15bd88",
        "skybg": "f602fa35780408175ec92330fc1ea4f3c3c094e22d23cfff4eb490b30b0f399e",
        "flags": "704f21ed96ad242a6c952ac05d25e9ecdf22d558d8c2fb7a9efc5dee02aa2b57",
    }
    fields = {}
    for k, digest in digests.items():
        path = P / f"AIS_438_sg23-fd-{k}.fits.gz"
        if not path.exists():
            res = requests.get(base + path.name, timeout=(25, 180))
            res.raise_for_status()
            assert sha256(res.content).hexdigest() == digest
            path.write_bytes(res.content)
        assert sha256(path.read_bytes()).hexdigest() == digest
        data, header = fits.getdata(path, header=True)
        wcs = WCS(header).celestial
        if k == "cnt":
            ref = wcs
            x, y = map(float, ref.world_to_pixel_values(RA, DEC))
            assert np.allclose(ref.proj_plane_pixel_scales()[0].to_value("arcsec"), 1.5)
            assert header["EXPTIME"] == 109
        if k == "flags":
            flags = wcs
        else:
            assert np.allclose(wcs.world_to_pixel_values(RA, DEC), [x, y], rtol=0, atol=0.01)
            assert np.allclose(wcs.pixel_scale_matrix, ref.pixel_scale_matrix)
        fields[k] = data
    # Transfer the same subpixel aperture across a 30 arcsec grid.
    dy, dx = np.mgrid[-20:21, -20:21]
    other = (dx != 0) | (dy != 0)
    ix = np.r_[0, 20 * dx[other]]
    iy = np.r_[0, 20 * dy[other]]
    yy, xx = np.mgrid[-9:10, -9:10]
    xx += round(x)
    yy += round(y)
    results = []
    for radius, correction in [(3.8, 0.20), (6.0, 0.10), (9.0, 0.07), (12.8, 0.05)]:
        inside = 1.5 * np.hypot(xx - x, yy - y) < radius
        col = ix[:, None] + xx[inside]
        row = iy[:, None] + yy[inside]
        c, e, b = [fields[k][row, col].astype(float) for k in ("cnt", "rrhr", "skybg")]
        ax, ay = flags.world_to_pixel_values(*ref.pixel_to_world_values(col, row))
        unflagged = fields["flags"][np.rint(ay).astype(int), np.rint(ax).astype(int)] == 0
        ok = (unflagged & (e > 0) & np.isfinite(e + b + c)).all(1)
        ok &= np.abs(e.mean(1) / e[0].mean() - 1) < 0.20
        assert ok[0]
        w = np.divide(1.0, e, out=np.zeros_like(e), where=e > 0)
        rate = (c * w - b).sum(1)
        control = rate[1:][ok[1:]]
        formal = np.sqrt((c[0] * w[0] ** 2).sum())
        scatter = np.std(control, ddof=1)
        error = max(formal, np.sqrt(scatter**2 + max(0.0, rate[0]) / e[0].mean()))
        results.append(
            dict(
                radius=radius,
                counts=float(c[0].sum()),
                background=float((b[0] * e[0]).sum()),
                response=e[0].mean(),
                rate=rate[0],
                formal=formal,
                control_sd=scatter,
                control_median=np.median(control),
                controls=len(control),
                as_bright=int(sum(control >= rate[0])),
                mag=18.82 - 2.5 * np.log10(rate[0]) - correction,
                stat_mag=2.5 / np.log(10) * error / rate[0],
            )
        )
    result = dict(x=x, y=y, measurements=results)
    (P / "ultraviolet.json").write_text(json.dumps(result, allow_nan=False, indent=2))
    return result


def light():
    from validate import reserve

    z = pd.read_csv(P / "centres.csv")
    solutions = atmosphere_runs()
    for row in solutions:
        row.update(consequences(row, z))
    q = measured(series(target()))
    shapes = []
    for mult in (1, 2):
        for cut in (25, 35, 45):
            shapes.append(dict(detector="AF", **waves(q, mult, cut)))
    sm = reserve()
    strict = measured(series(target(), strict=True))
    for tag, y in [
        ("AF-zero-flags", strict),
        ("AF2-9", q[q.af > 1]),
        ("AF-clip", q[q.loss.abs() < 0.28]),
        ("AF-zero-2-9", strict[strict.af > 1]),
        ("AF-zero-clip", strict[strict.loss.abs() < 0.28]),
    ]:
        shapes.append(dict(detector=tag, **waves(y, 2, 35)))
    for b, y in sm.groupby("band"):
        shapes.append(dict(detector=b, **waves(y, 2, 35)))
        shapes.append(dict(detector=b + "-no-bit7", **waves(y[(y["flags"] & 128) == 0], 2, 35)))
    out = dict(solutions=solutions, harmonics=shapes)
    (P / "light.json").write_text(json.dumps(out, allow_nan=False, indent=2))


def xray_apertures(tile, band, center):
    """Read eRASS1 apertures and check both the published limits and the warning flag."""
    from astropy import units as u
    from astropy.io import fits
    from astropy_healpix import HEALPix
    from scipy.special import gammaincc, gammainccinv

    from archive import xray_file

    hp = HEALPix(nside=65536, order="nested", frame="icrs")
    points = [center]
    if tile == "150129":
        points.extend(center.directional_offset_by(np.arange(8) * 45 * u.deg, 3 * u.arcmin))
    ids = [int(hp.skycoord_to_healpix(s)) for s in points]
    with fits.open(xray_file(tile, band, "UpperLimitTab")) as hd:
        ecf = hd[1].header["ECF"]
        data = hd[1].data
        cells = data[np.isin(data["healpix"], ids)]
        found = {int(c["healpix"]): {k: c[k].item() for k in data.names} for c in cells}
    assert len(found) == len(cells) == len(ids)
    rows = [found[k] for k in ids]
    for row in rows:
        # Flat nonnegative source intensity, fixed expected background.
        # Integrate the Poisson posterior, conditioning the total mean to exceed b.
        assert row["Exposure"] > 0
        shape = row["Counts"] + 1
        b = row["Bkg_counts"]
        limit = gammainccinv(shape, 0.0013 * gammaincc(shape, b)) - b
        expected = limit / (0.75 * row["Exposure"] * ecf)
        assert np.isclose(row["UL_B"], expected, rtol=0.001, atol=0)
        assert row["Flag_pos"] == int(b < 0.8 * row["Bkg_SourceMap"])
    return dict(ecf=ecf, aperture=rows[0], offsets=rows[1:])


def check_maps(band, target):
    """Inspect the counts and exposure at the star, independently of the upper-limit table."""
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy.wcs import WCS

    from archive import xray_file

    report = {}
    for kind in ("Image", "ExposureMap"):
        with fits.open(xray_file("150129", band, kind)) as h:
            w = WCS(h[0].header).celestial
            x, y = map(float, w.world_to_pixel(target))
            j, i = round(x), round(y)
            yy, xx = np.mgrid[i - 30 : i + 31, j - 30 : j + 31]
            r = target.separation(w.pixel_to_world(xx, yy)).arcsec
            z = h[0].data[yy, xx].astype(float)
            if kind == "Image":
                report["counts_20_30_40_50"] = [int(z[r < a].sum()) for a in (20, 30, 40, 50)]
                report["nearest_occupied_pixel_arcsec"] = float(r[z > 0].min())
                # Approximate visits only. Attitude samples are not exposure weights.
                if band == "024":
                    a = h["CORRATT1"].data
                    pointing = SkyCoord(a["RA"], a["DEC"], unit="deg")
                    t = a["TIME"][target.separation(pointing).deg < 0.5]
                    groups = np.split(t, np.flatnonzero(np.diff(t) > 1000) + 1)
                    ref = h[0].header["MJDREF"]
                    assert h[0].header["TIMESYS"] == "TT"
                    report["pointing_mjd_tt"] = [ref + np.mean(g) / DAY for g in groups]
            else:
                a = z[r < 40]
                report["exposure_40_s"] = [a.min(), a.mean(), a.max()]
    return report


def spin_budget(n, mass, inertia, parallax, drift):
    """Optimistic disk material torque at corotation. Fixed I, all drift intrinsic."""
    from astropy.constants import M_sun

    omega = 2 * np.pi / (n * PER)
    r = radius(mass)
    rc = (G * mass / omega**2) ** (1 / 3)
    assert rc > r
    torque = inertia * mass * M_sun.value * r**2 * omega * abs(drift / PER)
    rate = torque / np.sqrt(G * mass * rc)
    power = G * mass * rate / r
    flux = 1e3 * power / (4 * np.pi * (1000 / parallax * pc.value) ** 2)
    return dict(r_km=r / 1e3, corotation_km=rc / 1e3, mdot_solar_per_yr=rate * YEAR / M_sun.value,
                spin_erg_s=torque * omega * 1e7, potential_erg_s=power * 1e7, flux_cgs=flux)


def spin():
    from itertools import product

    from astropy.coordinates import SkyCoord

    from archive import DEC, RA, xray_cones

    target = SkyCoord(RA, DEC, unit="deg")
    control = SkyCoord("12h52m24.22s -29d14m56.8s")
    out = dict(neighbors=xray_cones({"EX Hya": control, "J0952": target}), bands={})
    plx, err = 1.301927, 0.256579
    for band in ("024", "023"):
        ref = xray_apertures("194120", band, control)
        assert ref["aperture"]["Counts"] > 100 + ref["aperture"]["Bkg_counts"]
        sky = xray_apertures("150129", band, target)
        maps = check_maps(band, target)
        a = sky["aperture"]
        assert maps["exposure_40_s"][0] > 0.9 * a["Exposure"]
        assert a["Counts"] == 0 and maps["counts_20_30_40_50"][2] == 0
        sky.update(control=ref["aperture"], maps=maps, models=[])
        sky["luminosity_limit_erg_s"] = a["UL_B"] * 4 * np.pi * (1e5 * pc.value / plx)**2
        for n in (1, 2):
            model = spin_budget(n, 0.6, 0.2, plx, PDOT)
            limits = []
            # A sensitivity envelope, not posterior draws. Keep the extreme cases.
            grid = product(np.linspace(0.25, 1.1, 86), (0.1, 0.25),
                           (plx - err, plx + err), (PDOT - SD, PDOT + SD))
            for m, k, par, dp in grid:
                trial = spin_budget(n, m, k, par, dp)
                limits.append((a["UL_B"] / trial["flux_cgs"], m, k, par, dp))
            model["pulses_per_spin"] = n
            model["fraction_limit"] = a["UL_B"] / model["flux_cgs"]
            model["envelope"] = [min(limits), max(limits)]
            scale = a["Exposure"] * 0.75 * sky["ecf"]
            model["counts_1_and_0p1_percent"] = [scale * model["flux_cgs"] * x for x in (0.01, 0.001)]
            sky["models"].append(model)
        out["bands"][band] = sky
    (P / "spin.json").write_text(json.dumps(out, allow_nan=False, indent=2))


if __name__ == "__main__":
    import sys

    if "spin" in sys.argv:
        spin()
    elif "uv" in sys.argv:
        print(ultraviolet())
    elif "light" in sys.argv:
        light()
    elif "check" in sys.argv:
        check_integral()
    elif "converge" in sys.argv:
        converge(19, 4)
    else:
        run("repeat" in sys.argv)
