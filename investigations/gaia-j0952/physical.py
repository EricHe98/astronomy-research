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


if __name__ == "__main__":
    import sys

    if "check" in sys.argv:
        check_integral()
    elif "converge" in sys.argv:
        converge(19, 4)
    else:
        run("repeat" in sys.argv)
