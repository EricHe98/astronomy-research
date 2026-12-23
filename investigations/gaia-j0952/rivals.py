"""Can another cycle count, an unchanging orbit or a smooth wave predict the dips?"""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import ndtr

from archive import P, series, target
from clock import distances, eph, estimate, measured, seal
from validate import test

E0, P0, S0 = seal["epoch"]


def robust(r):
    return np.sign(r) * np.sqrt(5 * np.log1p(r * r / 4.0))


def dev(q, pred):
    return np.sum(robust((q.loss - pred) / q.error) ** 2)


def anchor(r):
    u = (E0 - r.mid) / r.b
    phase = r.offset + u * (r.n + u * (r.q + u * r.jerk))
    p = r.b / (r.n + u * (2 * r.q + 3 * r.jerk * u))
    t = E0 - (phase - 2 * np.rint(phase / 2)) * p
    return t, p, r.pdot, r.even, r.odd, r.zero, r.sigma


def profile(t, dt, t0, p, s, even, odd, zero, sigma):
    d, k = distances(t, t0, p, s)
    amplitude = np.where(k % 2, odd, even)
    return zero + amplitude * np.sqrt(2 * np.pi) * sigma / dt * (
        ndtr((d + 0.5 * dt) / sigma) - ndtr((d - 0.5 * dt) / sigma)
    )


def refine(q, seed, fixed=False):
    t, dt, y, e = (q[k].to_numpy() for k in ["t", "dt", "loss", "error"])
    t0, p, s = seed[:3]
    scale = np.array([1.0, p / 1.0e8, (p / 1.0e8) ** 2 * 2.0])

    def unpack(z):
        b = np.array([z[0], z[1], 0.0 if fixed else z[2]])
        return (*(np.array([t0, p, 0.0 if fixed else s]) + b * scale), *z[-4:])

    def resid(z):
        return robust((profile(t, dt, *unpack(z)) - y) / e)

    n = 2 if fixed else 3
    z = np.r_[np.zeros(n), seed[3:]]
    lo = np.r_[-np.repeat([40.0, 50.0, 100.0][:n], 1), 0.0, 0.0, -0.12, 2.8]
    hi = np.r_[np.array([40.0, 50.0, 100.0][:n]), 1.05, 1.05, 0.12, min(0.15 * p, 70.0)]
    z = z.clip(lo, hi)

    def jac(z):
        h = np.r_[np.full(n, 0.001), 0.00002, 0.00002, 0.00002, 0.0004]
        r = resid(z)
        return np.stack([(resid(z + d) - r) / step for d, step in zip(np.diag(h), h)], axis=1)

    opt = least_squares(resid, z, jac=jac, bounds=(lo, hi), x_scale="jac", max_nfev=75, ftol=2.0e-7)
    return dict(
        zip(["epoch", "p", "dp", "even", "odd", "zero", "sigma"], unpack(opt.x)), cost=2 * opt.cost
    )


def external(h, row):
    b = h.copy()
    pred = profile(
        b.t.to_numpy(),
        b.dt.to_numpy(),
        *[row[k] for k in ("epoch", "p", "dp", "even", "odd", "zero", "sigma")],
    )
    b["pred"] = -np.log(np.clip((1.0 - pred) / (1.0 - row["zero"]), 0.01, 1.0))
    return test(b, run=False).get("gain", 0.0)


def compare():
    q = measured(series(target()))
    decam = pd.read_csv(P / "decam.csv")
    seeds = pd.read_csv(P / "cycles.csv")
    rows = []
    for r in seeds.itertuples():
        a = refine(q, anchor(r), not r.variable)
        a["label"] = "curved" if r.variable else "steady"
        a["rank"] = r.Index + 1
        rows.append(a)
    # Also refit explicit local aliases missed if only strong seeds survive.
    for m in [1.0, 0.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]:
        for fixed in [True, False]:
            offsets = np.arange(-90.0, 95.0, 15.0) if fixed else [0.0]
            for o in offsets:
                # Centre initial epochs on different parts of the expected
                # accumulated timing residual for the local steady model.
                for k in range(max(1, int(m))):
                    a = refine(
                        q, [E0 + o + k * P0, m * P0, m * S0, 0.39, 0.39, -0.007, 7.33], fixed
                    )
                    a["label"] = "steady" if fixed else "multiple"
                    a["rank"] = -m
                    rows.append(a)
    z = pd.DataFrame(rows).sort_values("cost").reset_index(drop=True)
    # Integer even/odd eclipses make an exact half-spacing description
    # possible with one depth zero. Group those equivalent predictions.
    z["same_family"] = ((abs(z.p - P0) < 0.0006) | (abs(2 * z.p - P0) < 0.0006)) & (z.dp != 0.0)
    z["decam"] = [external(decam, a) for a in z.to_dict("records")]
    z.to_csv(P / "periods.csv", index=False)
    rivals = [
        z.iloc[0],
        z[~z.same_family].iloc[0],
        z[z.dp == 0.0].iloc[0],
        z[(abs(z.p - P0) < 0.0006) & (z.dp == 0.0)].iloc[0],
        z[z.p > 1800].iloc[0],
    ]
    print("best, rival, steady, local steady, long spacing")
    print(pd.DataFrame(rivals).to_string(index=False))
    print("null", dev(q, q.loss.median()))
    for a in (series(target()), series(target(), corrected=True), series(target(), strict=True)):
        b = measured(a)
        v, chi, cv = estimate(b, "gauss", same=True)
        print("N", len(b), eph(v), np.round(v[3:7], 4), "cost", round(chi, 1), flush=True)


def pulse(t, duration, coef, shape):
    """All trial clocks use the same two free depths and analytic boxcar integrals."""
    epoch, per, dot, even, odd, zero, width = coef
    d, k = distances(t, epoch, per, dot)
    # Sum adjacent pulses too, for long integrations near a phase boundary.
    amp = np.where(k % 2, odd, even)

    def area(x):
        if shape == "gauss":
            return np.sqrt(2 * np.pi) * width * ndtr(x / width)
        u = np.clip(x / width, -1, 1)
        return width * 0.5 * (u + np.sin(np.pi * u) / np.pi)

    def part(x):
        return (area(x + duration / 2) - area(x - duration / 2)) / duration

    return zero + amp * part(d) + (odd + even - amp) * (part(d - per) + part(d + per))


def trial(q, start, shape, fixed):
    t, dt, y, err = [q[k].to_numpy() for k in ("t", "dt", "loss", "error")]
    base = np.array(start)
    scale = np.array([1.0, 1.0e-5, 1.0e-12, 1.0, 1.0, 1.0, 1.0])
    active = np.arange(7) != (2 if fixed else -1)

    def values(u):
        a = base.copy()
        a[active] += u * scale[active]
        return a

    def residual(u):
        return robust((pulse(t, dt, values(u), shape) - y) / err)

    def jac(u):
        step = np.array([0.001, 0.0003, 0.0003, 0.00002, 0.00002, 0.00002, 0.0005])[active]
        return np.stack(
            [(residual(u + i) - residual(u - i)) / (2 * h) for i, h in zip(np.diag(step), step)], 1
        )

    lo, hi = bounds(base[1], shape)
    lo[:3] = base[:3] - scale[:3] * [50, 60, 20]
    hi[:3] = base[:3] + scale[:3] * [50, 60, 20]
    result = least_squares(
        residual,
        np.zeros(active.sum()),
        jac=jac,
        x_scale="jac",
        ftol=2.0e-8,
        bounds=(((lo - base) / scale)[active], ((hi - base) / scale)[active]),
        max_nfev=700,
    )
    if not result.success:
        raise RuntimeError((result.message, result.optimality, result.x, result.cost))
    cov = np.zeros((7, 7))
    cov[np.ix_(active, active)] = np.linalg.pinv(result.jac.T @ result.jac)
    return values(result.x), cov, result.cost * 2


def bounds(per, shape):
    return (
        np.array([-np.inf] * 3 + [0.0, 0.0, -0.12, 2.8]),
        np.array(
            [np.inf] * 3
            + [
                1.0,
                1.0,
                0.12,
                min(per * 0.15, 70.0) if shape == "gauss" else min(per * 0.30, 140.0),
            ]
        ),
    )


def families(q):
    z = pd.read_csv(P / "periods.csv")
    ref = np.array([E0, P0, S0, *seal["gauss"][3:7]])
    b = z[z.dp.eq(0)]

    def seed(row):
        return row["epoch p dp even odd zero sigma".split()].to_numpy(float)

    for name, start in [
        ("clock", ref),
        ("local", seed(b[abs(b.p - P0) < 0.0006].iloc[0])),
        ("other", seed(z[~z.same_family].iloc[0])),
        ("steady", seed(b.iloc[0])),
    ]:
        fixed = start[2] == 0
        for shape in ("gauss", "cos"):
            center = start.copy()
            if shape == "cos":
                center[-1] *= 2.355
            par, curv, cost = trial(q, center, shape, fixed)
            days = q.t.to_numpy() / 86400.0
            covs = {"curvature": curv.tolist()}
            for label, groups in [
                ("campaign", np.cumsum(np.r_[True, np.diff(days) > 5])),
                ("semester", np.floor(days / 182.625)),
            ]:
                a = np.stack(
                    [trial(q[groups != g], par, shape, fixed)[0] for g in np.unique(groups)]
                )
                a = (a - par) / [1.0, 1.0e-5, 1.0e-12, 1.0, 1.0, 1.0, 1.0]
                covs[label] = (np.cov(a, rowvar=False, bias=True) * (len(a) - 1)).tolist()
            print(name, shape, cost, par, flush=True)
            yield dict(name=name, shape=shape, par=par.tolist(), cost=cost, cov=covs)


def draws(item, n=2048):
    # Same standardized random variates per family. Draw one entire clock
    # per realization to preserve correlations over years and across filters.
    rng = np.random.default_rng(9523827)
    par = np.array(item["par"])
    lo, hi = bounds(par[1], item["shape"])
    for key, cov in item["cov"].items():
        vals, vec = np.linalg.eigh(cov)
        L = (vec * np.sqrt(np.maximum(0.0, vals))) @ vec.T
        a = par + rng.standard_normal((4 * n, 7)) @ L.T * [1.0, 1.0e-5, 1.0e-12, 1.0, 1.0, 1.0, 1.0]
        ok = np.all((a > lo) & (a < hi), 1)
        assert ok.sum() >= n
        yield key, a[ok][:n], 1.0 - np.mean(ok)


def forecasts(data, families):
    from scipy.special import logsumexp

    groups = pd.factorize(data.band)[0]
    t, dt, y, e = [data[k].to_numpy() for k in ("t", "dt", "loss", "error")]
    wt = e**-2

    def center(a):
        a = a.copy()
        for g in np.unique(groups):
            i = groups == g
            a[..., i] -= np.average(a[..., i], axis=-1, weights=wt[i])[..., None]
        return a

    y = center(y)

    def gain(x):
        return ((2 * y - x) * x) @ wt

    def stats(x):
        return dict(
            mean_gain=gain(x.mean(axis=0)),
            mixture_gain=2 * (logsumexp(gain(x) / 2) - np.log(len(x))),
            noisy_gain=2 * (logsumexp(gain(x) / 4.5) - np.log(len(x))),
        )

    out = {}
    for name in dict.fromkeys(f["name"] for f in families):
        joint, blocks = [], {}
        for f in families:
            if f["name"] != name:
                continue
            for method, a, bad in draws(f):
                pred = pulse(t[None, :], dt[None, :], a.T[:, :, None], f["shape"])
                loss = -np.log(np.maximum(0.01, (1 - pred) / (1 - a[:, 5, None])))
                x = center(loss)
                blocks[f["shape"] + "_" + method] = dict(rejected=bad, **stats(x))
                joint.append(x)
        x = np.vstack(joint)
        out[name] = dict(
            blocks=blocks, **stats(x), mean=x.mean(axis=0).tolist(), sd=x.std(axis=0).tolist()
        )
    for label, prior, score in [
        ("nominal", [0.25] * 4, "mixture_gain"),
        ("skeptical", [0.02, 0.33, 0.32, 0.33], "noisy_gain"),
    ]:
        logw = np.log(prior) + 0.5 * np.array([r[score] for r in out.values()])
        for r, w in zip(out.values(), np.exp(logw - logsumexp(logw))):
            r[label] = w
    return out


def uncertainty():
    import json

    q = measured(series(target()))
    models = list(families(q))
    (P / "ensembles.json").write_text(json.dumps(models, indent=2))
    a = pd.read_csv(P / "decam.csv")
    answer = {}
    for label, b in [("all", a), ("omit2018", a[a.campaign != 58259])]:
        out = forecasts(b, models)
        print(label, pd.DataFrame(out).T[["mean_gain", "mixture_gain", "nominal", "skeptical"]])
        answer[label] = out
    (P / "forecast.json").write_text(json.dumps(answer, indent=2))
    (P / "timetable.json").write_text(json.dumps(calendar(models), indent=2))


def ctio_clock():
    """Convert between CTIO UTC and barycentric seconds from JD 2459000.5."""
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers

    from archive import DAY, DEC, RA

    iers.conf.auto_download = False
    iers.conf.iers_degraded_accuracy = "warn"
    site = EarthLocation.from_geodetic(-70.815, -30.165, 2200.0)
    target = SkyCoord(RA, DEC, unit="deg")

    def to_bjd(t):
        return ((t.tdb + t.light_travel_time(target)).jd - 2459000.5) * DAY

    def utc(t):
        # Invert the barycentric correction at the observatory, including
        # relativistic time conversion, by iteration to better than 1 ms.
        u = Time(2459000.5 + t / DAY, format="jd", scale="tdb", location=site)
        for _ in range(3):
            u = Time(u.tdb.jd + (t - to_bjd(u)) / DAY, format="jd", scale="tdb", location=site)
        assert np.max(np.abs(to_bjd(u) - t)) < 0.001
        return u.utc

    return to_bjd, utc, target, site


def calendar(families):
    """Return consecutive nominal events and the nearest rival centers to each one."""
    from astropy.coordinates import AltAz
    from astropy.time import Time

    from archive import DAY
    from validate import projection

    to_bjd, utc, target, site = ctio_clock()

    def mid(k, v):
        # Invert exactly the phase law used for the flux fit.
        t = v[0] + k * v[1]
        for _ in range(3):
            x = (t - v[0]) / v[1]
            t -= v[1] * (x * (1 + x * v[2] * (-0.5 + x * v[2] * 11 / 18)) - k)
        return t

    anchors = Time(
        [
            "2027-01-15T05:00:00",
            "2027-02-15T04:00:00",
            "2027-03-15T02:00:00",
            "2028-02-15T04:00:00",
        ],
        scale="utc",
        location=site,
    )
    _, k0 = distances(to_bjd(anchors), E0, P0, S0)
    k = (k0[:, None] + np.arange(11)).ravel()
    t = mid(k, (E0, P0, S0))
    u = utc(t)
    alt = target.transform_to(AltAz(obstime=u, location=site)).alt.deg
    events = [
        dict(
            k=int(i),
            bjd_tdb=round(2459000.5 + a / DAY, 9),
            ctio_utc=b,
            altitude_deg=round(float(h), 1),
        )
        for i, a, b, h in zip(k, t, u.isot, alt)
    ]
    for name in dict.fromkeys(f["name"] for f in families):
        subset = [f for f in families if f["name"] == name]
        first = subset[0]["par"]
        _, cycle = distances(t, *first[:3])
        samples = np.vstack([a for f in subset for method, a, bad in draws(f)])
        ts = mid(cycle[:, None], samples.T[:, None, :])
        med = np.quantile(ts, [0.025, 0.16, 0.50, 0.84, 0.975], axis=1)
        for i, (row, center) in enumerate(zip(events, mid(cycle, first))):
            delta = med[:, i] - t[i]
            row[name] = dict(
                k=int(cycle[i]),
                center_s=round(center - t[i], 3),
                offset_s=np.round(delta, 3).tolist(),
                ambiguous=bool(delta[-1] - delta[0] >= first[1]),
                depth=round(first[3 + cycle[i] % 2] / (1 - first[5]), 3),
            )
        if name == "clock":
            for row, a in zip(events, projection(t)):
                row["frozen_sigma_s"] = round(float(a), 3)
    return events


def wfi_predict(table, power=11, seed=3837, pilot_seed=None):
    """Predict WFI fluxes with balanced, density-corrected importance sampling."""
    import json

    from scipy.special import logsumexp, ndtri
    from scipy.stats import qmc

    from validate import wfi_project

    b = pd.DataFrame(table).query("keep")
    t, dt, y, e = [b[k].to_numpy() for k in ["t", "dt", "relative", "err"]]
    clean = wfi_project(t, e)
    loss = clean(1 - y)
    families = json.loads((P / "ensembles.json").read_bytes())
    full = {}
    # Matched standardized residuals across the competing models.
    z = ndtri(qmc.Sobol(8, scramble=True, seed=seed).random_base2(power))
    if pilot_seed is None:
        pilot_seed = int(np.random.SeedSequence([seed, 1]).generate_state(1)[0])
    zi = ndtri(qmc.Sobol(8, scramble=True, seed=pilot_seed).random_base2(11))
    units = np.array([1.0, 1.0e-5, 1.0e-12, 1.0, 1.0, 1.0, 1.0])
    for f in families:
        shape = f["shape"]
        center = np.array(f["par"])
        lo, hi = bounds(center[1], shape)
        k = np.rint((t.mean() - center[0]) / center[1])
        tangent = np.array([1.0, k, 0.5 * center[1] * k * k, 0.0, 0.0, 0.0, 0.0]) * units
        cells = full.setdefault(f["name"], {})
        for tag, cov in f["cov"].items():
            vals, vec = np.linalg.eigh(cov)
            L = (vec * np.sqrt(np.maximum(0.0, vals))) @ vec.T
            a = tangent @ L
            v = a / np.linalg.norm(a)
            case, scans = {}, {}
            for jitter in [0.0, 15.0]:
                # Use the held-out data only to allocate numerical integration effort.
                # The predictive distribution is still the truncated Gaia fit.
                def parameters(u):
                    par = center + (u[..., :7] @ L.T) * units
                    par[..., 0] += jitter * u[..., 7]
                    return par

                def signals(coef):
                    v = coef.T[:, :, None]
                    return (pulse(t[None, :], dt[None, :], v, shape) - v[5]) / (1 - v[5])

                def metrics(u):
                    b = parameters(u)
                    ok = np.all((b > lo) & (b < hi), axis=1)
                    frac = signals(b[ok])
                    pred = clean(frac)
                    return ok, frac, 2 * (pred @ loss), np.sum(pred**2, axis=1)

                def mode(start, r, s):
                    def residual(u):
                        par = parameters(u)
                        valid = np.clip(par, lo, hi)
                        model = clean(signals(valid[None, :])[0])
                        return np.r_[
                            u, (loss - r * model) / s, (par - valid)[3:] * [200, 200, 200, 3]
                        ]

                    def deriv(u):
                        return np.column_stack(
                            [
                                (residual(u + h) - residual(u - h)) / 0.0004
                                for h in np.eye(8) * 0.0002
                            ]
                        )

                    fit = least_squares(residual, start, jac=deriv, max_nfev=60, ftol=1e-6)
                    chol = np.linalg.cholesky(np.linalg.inv(fit.jac.T @ fit.jac)) * 1.4
                    return fit.x, chol

                # A 1-D quadrature at fixed pulse shape. Search well
                # into the tails: even perfect agreement gains at most loss @ loss.
                axis = np.r_[a, jitter]
                sigma = np.linalg.norm(axis)
                direction = axis / sigma
                radius = np.ceil(np.sqrt(loss @ loss + 100))
                n = max(400, int(np.ceil(radius * sigma / 0.25)))
                x = np.linspace(-radius, radius, 2 * n + 1)
                profile = np.tile(center, (len(x), 1))
                profile[:, 0] += x * sigma
                wave = clean(signals(profile))
                linear, squared = 2 * (wave @ loss), np.sum(wave**2, axis=1)
                curve = linear - squared - x**2

                def integral(step):
                    return 2 * (logsumexp(curve[::step] / 2) - logsumexp(-(x[::step] ** 2) / 2))

                scans[str(int(jitter))] = dict(
                    sigma_s=sigma,
                    peak_s=x[np.argmax(curve)] * sigma,
                    fixed_shape_gain=integral(1),
                    half_grid_gain=integral(2),
                )
                # Preserve the arrival shift if the minimum-norm start has
                # unphysical depths or width. Reset shape in the nullspace.
                shape_map = np.column_stack((L[3:], np.zeros(4)))
                undo = np.linalg.pinv(shape_map - np.outer(shape_map @ direction, direction))

                boost = np.eye(8)
                boost[:7, :7] += 1.5 * np.outer(v, v)
                assert np.isclose(np.linalg.slogdet(boost)[1], np.log(2.5))
                pilot = np.vstack([zi, zi @ boost.T])
                keep, _, cross, quad = metrics(pilot)
                pilot = pilot[keep]
                props = [(np.zeros(8), np.eye(8)), (np.zeros(8), boost)]
                for r, s in [(1.0, 1.0), (0.8, 1.0), (1.2, 1.0), (1.0, 2.0)]:
                    top = np.argmax((r * cross - r * r * quad) / s**2 - np.sum(pilot**2, 1))
                    props.append(mode(pilot[top], r, s))
                    # Seed separated arrival modes as well as the random pilot.
                    merit = (r * linear - r * r * squared) / s**2 - x**2
                    peaks = (
                        np.flatnonzero((merit[1:-1] > merit[:-2]) & (merit[1:-1] >= merit[2:])) + 1
                    )
                    for j in peaks[merit[peaks] >= merit.max() - 60]:
                        start = direction * x[j]
                        par = parameters(start)
                        if np.any((par <= lo) | (par >= hi)):
                            start -= undo @ (shape_map @ start)
                        props.append(mode(start, r, s))
                u = np.vstack([avg + z @ chol.T for avg, chol in props])
                ok, frac, twice, square = metrics(u)
                u = u[ok]
                den = []
                for avg, chol in props:
                    d = (u - avg) @ np.linalg.inv(chol).T
                    # The symmetric boost is not triangular.
                    logdet = np.linalg.slogdet(chol)[1]
                    den.append(-0.5 * np.sum(d * d, 1) - logdet)
                lp = -0.5 * np.sum(u * u, 1) - logsumexp(den, axis=0)
                lp -= logsumexp(lp)
                if not jitter:
                    mu = np.exp(lp) @ frac
                    sd = np.sqrt(np.exp(lp) @ (frac - mu) ** 2)
                for r, s in [(1.0, 1.0), (0.8, 1.0), (1.2, 1.0), (1.0, 1.5), (1.0, 2.0)]:
                    score = lp + 0.5 * (r * twice - r * r * square) / (s * s)
                    mass = logsumexp(score)
                    if r == s == 1:
                        scans[str(int(jitter))].update(
                            posterior_mean_s=np.exp(score - mass) @ (u @ axis), proposals=len(props)
                        )
                    case[f"{jitter:g}_{r:g}_{s:g}"] = dict(
                        gain=2 * mass, ess=np.exp(-logsumexp(2 * (score - mass)))
                    )
            cells[shape + "_" + tag] = dict(
                accepted_jitter15=int(ok.sum()),
                arrival=scans,
                phase_sigma=np.linalg.norm(a),
                mean=mu,
                sd=sd,
                case=case,
            )
    out = {}
    for name, cells in full.items():
        members = list(cells.values())
        mean = np.mean([c["mean"] for c in members], axis=0)
        var = np.mean([c["sd"] ** 2 + (c["mean"] - mean) ** 2 for c in members], axis=0)
        score = {}
        for key in members[0]["case"]:
            g = np.array([c["case"][key]["gain"] / 2 for c in members])
            ess = np.array([c["case"][key]["ess"] for c in members])
            s = logsumexp(g)
            score[key] = dict(
                gain=2 * (s - np.log(len(g))), ess=1 / np.sum(np.exp(2 * (g - s)) / ess)
            )
        for c in members:
            c.pop("mean")
            c.pop("sd")
        out[name] = dict(mean=mean.tolist(), sd=np.sqrt(var).tolist(), score=score, blocks=cells)
    return out


if __name__ == "__main__":
    import sys

    if "ensemble" in sys.argv:
        uncertainty()
    else:
        compare()
