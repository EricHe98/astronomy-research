"""Profile clocks against external light, comparison stars and astrophysical impostors."""

import json

import numpy as np
import pandas as pd
from astropy.constants import GM_sun, au, c
from scipy.optimize import least_squares
from scipy.special import logsumexp, ndtr

from archive import DAY, HERE, P, series, target
from clock import distances, measured, seal
from rivals import dev, profile, robust
from validate import V, fraction, readtable, reserve, test

E, PER, DP = seal["epoch"]


def individual(q):
    # The same morphology selection as in the discovery. Estimate one
    # centre on each visit without using the final ephemeris as a prior.
    from screen import events

    ids = events()[1]
    rows = []
    for i in ids:
        b = q[q.visit == i]
        t = b.t.to_numpy()
        d, k = distances(np.array([np.mean(t)]), E, PER, DP)
        trial = np.arange(-55, 55.01, 0.1) + np.median(t)
        y = b.loss.to_numpy()
        err = b.error.to_numpy()
        dt = b.dt.to_numpy()
        centre = t[None, :] - trial[:, None]
        area = V[3] * np.sqrt(2 * np.pi) * V[6]
        expected = V[5] + area / dt * (
            ndtr((centre + dt * 0.5) / V[6]) - ndtr((centre - dt * 0.5) / V[6])
        )
        obj = (robust((expected - y) / err) ** 2).sum(1)
        a = np.argmin(obj)
        scale = np.exp(-0.5 * (obj - obj[a]))
        lo, hi = np.interp([0.16, 0.84], np.cumsum(scale) / scale.sum(), trial)
        cycle = int(k[0])
        # Compare each timed event with the tangent ephemeris.
        linear = E + cycle * PER
        rows.append(
            dict(
                visit=i,
                t=trial[a],
                k=cycle,
                oc=trial[a] - linear,
                lo=lo - linear,
                hi=hi - linear,
                outer=bool(a in (0, len(trial) - 1)),
            )
        )
    z = pd.DataFrame(rows)
    z.to_csv(P / "centres.csv", index=False)
    return z


def column(t, dt, h, p=PER, dp=DP):
    # A smooth comparison with arbitrary phases, exposure integrated.
    x = (t - E) / p
    phase = x * (1.0 + x * dp * (-0.5 + x * dp * (11.0 / 18.0)))
    return np.column_stack(
        [np.ones(len(t))]
        + [
            func(2 * np.pi * k * phase) * np.sinc(k * dt / p)
            for k in range(1, h + 1)
            for func in (np.cos, np.sin)
        ]
    )


def smooth(q, h):
    design = column(q.t.to_numpy(), q.dt.to_numpy(), h)
    y = q.loss.to_numpy()
    e = q.error.to_numpy()
    opt = least_squares(lambda x: robust((design @ x - y) / e), np.zeros(1 + 2 * h))
    return opt.x, 2 * opt.cost


def compare(q, decam):
    z = pd.read_csv(P / "periods.csv")
    sm = reserve()
    sm = sm[sm.band.eq("sm")]
    result = {}

    def add(label, predict, cost):
        r = dict(cost=cost)
        for name, u in (("decam", decam), ("sm", sm)):
            b = u.copy()
            v = predict(b.t.to_numpy(), b.dt.to_numpy())
            b["pred"] = v if name == "sm" else -np.log1p(-v.clip(-0.8, 0.99))
            r[name] = test(b, run=False).get("gain", 0.0)
        result[label] = r

    use = V.copy()
    add("clock", fraction, dev(q, profile(q.t.to_numpy(), q.dt.to_numpy(), E, PER, DP, *use[3:7])))
    for label, r in [
        ("steady", z[z.dp == 0].iloc[0]),
        ("local", z[(z.dp == 0) & (abs(z.p - PER) < 0.0006)].iloc[0]),
        ("other", z[~z.same_family].iloc[0]),
    ]:
        coef = [r[k] for k in ("epoch", "p", "dp", "even", "odd", "zero", "sigma")]
        add(label, lambda t, dt: (profile(t, dt, *coef) - r.zero) / (1.0 - r.zero), r.cost)
    # A sinusoid and an asymmetric rotating/pulsating source with three
    # arbitrary harmonics get the actual measured drift for free.
    for h in [1, 3, 6]:
        par, loss = smooth(q, h)
        add("wave" + str(h), lambda t, dt: column(t, dt, h) @ par, loss)
    # Published classifier feature, not a claimed catalogue orbit.
    p = DAY / 12.480718
    design = column(q.t.to_numpy(), q.dt.to_numpy(), 3, p, 0.0)
    fit = least_squares(
        lambda u: robust((design @ u - q.loss.to_numpy()) / q.error.to_numpy()), np.zeros(7)
    )
    add("classifier", lambda t, dt: column(t, dt, 3, p, 0.0) @ fit.x, 2 * fit.cost)
    # Instrument pattern, including the recurrent AF6–7 depression concern.
    indexes = q.af.to_numpy() - 1
    y = q.loss.to_numpy()
    e = q.error.to_numpy()
    fit = least_squares(lambda v: robust((y - v[indexes]) / e), np.zeros(9))
    result["detector"] = dict(cost=2 * fit.cost, decam=0.0, sm=0.0)
    return result


def compare_field(q):
    # Apply the same apparent losses to stars observed in the same frames.
    # Cut only on uncertainty, position and flags, never on their variability.
    b = readtable("neighbor").rename(columns=dict(mag_aper2="mag", magerr_aper2="err"))
    b = b[
        (b.objectid != "159187_9925")
        & b["flags"].lt(4)
        & b.err.between(0.0001, 0.2)
        & b.mag.between(14.0, 24.0)
    ]
    cols = "exposure band pred zp campaign mad".split()
    b = b.merge(q[cols], on="exposure", validate="m:1").drop_duplicates(["objectid", "exposure"])
    b["loss"] = (b.mag - b.zp) * np.log(10) / 2.5
    b["error"] = np.hypot(b.err, np.maximum(0.01, b.mad * 1.4826)) * np.log(10) / 2.5
    b = b[b.groupby("objectid").exposure.transform("size") >= 12]
    out = []
    for key, a in b.groupby("objectid"):
        s = test(a, run=False)
        if s["power"] >= 3:
            out.append(dict(id=key, **s))
    x = pd.DataFrame(out)
    x.to_csv(P / "field.csv", index=False)
    return dict(
        n=len(x),
        median=x.z.median(),
        scatter=1.4826 * np.median(abs(x.z - x.z.median())),
        extreme=x.z.max(),
        n5=int(sum(x.z >= 5)),
        fixed=x.gain.max(),
        as_good=int(sum(x.gain >= test(q)["gain"])),
    )


def weights(results):
    # Model weights conditional on the Gaia-derived point forecasts. Only
    # independent DECam fluxes contribute. The sky mapper shares visits.
    # A genuinely unresolved eclipsing background object is deliberately
    # allowed to mimic the same pulse exactly, even across filters.
    labels = ["clock", "local", "other", "steady", "wave1", "wave3", "wave6", "detector", "blend"]
    scores = np.array([results["clock" if k == "blend" else k]["decam"] for k in labels])
    out = {}
    for name, prior, noise in [
        ("neutral", [0.25, 0.15, 0.10, 0.10, 0.10, 0.10, 0.10, 0.099, 0.001], 1.0),
        ("skeptical", [0.02, 0.08, 0.15, 0.15, 0.15, 0.15, 0.15, 0.14, 0.01], 1.5),
    ]:
        assert np.isclose(sum(prior), 1)
        v = np.log(prior) + 0.5 * scores / noise**2
        out[name] = dict(zip(labels, np.exp(v - logsumexp(v))))
    return out


def outer():
    # An initially edge-on, circular outer orbit at maximum projected
    # acceleration can imitate a smooth curvature with vanishing jerk.
    acc = c.value * abs(DP / PER)
    rows = []
    for mass in [0.1, 0.5, 1.0]:
        a = np.sqrt(GM_sun.value * mass / acc)
        omega = np.sqrt(GM_sun.value * (mass + 1.0) / a**3)
        t = 2.75 * 365.25 * DAY
        tau = acc / omega**2 / c.value * (1 - np.cos(omega * t))
        approx = acc * t * t / (2 * c.value)
        rows.append(
            dict(
                mass=mass,
                acc=acc,
                au=a / au.value,
                yr=2 * np.pi / omega / (365.25 * DAY),
                end_difference=approx - tau,
            )
        )
    return rows


def center_check(z):
    # Times are seconds relative to the tangent ephemeris. Sort by time,
    # never by the per-batch transit index, which wraps in the middle.
    z = z.sort_values("k")
    x = z.k.to_numpy() / 1.0e5
    y = z.oc.to_numpy()
    w = 1.0 / np.hypot(1.0, 0.5 * (z.hi - z.lo).to_numpy())
    t = E + PER * z.k.to_numpy() + y
    group = np.cumsum(np.r_[True, np.diff(t) > DAY])

    def fit(keep, deg):
        coef = np.polyfit(x[keep], y[keep], deg, w=w[keep])
        res = y[keep] - np.polyval(coef, x[keep])
        return dict(
            coef=coef.tolist(),
            rms=np.sqrt(np.average(res**2, weights=w[keep] ** 2)),
            dp=2 * coef[0] / (PER * 1.0e10) if deg == 2 else 0.0,
        )

    return dict(
        years=np.ptp(t) / (365.25 * DAY),
        groups=int(group.max()),
        constant=fit(group > 0, 1),
        quadratic=fit(group > 0, 2),
        omit_dp=[fit(group != g, 2)["dp"] for g in np.unique(group)],
    )


def alternatives(q, z):
    """Evaluate a surface-contrast bound and exact circular light-time counterexamples."""
    from validate import fraction

    # A fixed, isotropically radiating map, intensity 0..Imax. The flux
    # is the integral of I(n) max(n.dot(view),0). Its largest possible fall
    # through an angle theta is pi Imax sin(theta/2). Boxcar averaging
    # preserves the bound. At half the maximum disk brightness, this
    # gives a deliberately steep, symmetric V-shaped recovery envelope.
    d, k = distances(q.t.to_numpy(), E, PER, DP)
    t, dt, y, err = (q[a].to_numpy() for a in ["t", "dt", "loss", "error"])
    grid, wt = np.polynomial.legendre.leggauss(25)
    tests = []
    for interval in [PER, 2 * PER]:
        r = abs(d[:, None] + grid * dt[:, None] / 2)
        for minimum in [0.5, 0.25]:

            def profile0(v):
                baseline, depth = v
                return baseline + (
                    np.maximum(0, depth - (1 - baseline) * np.sin(np.pi * r / interval) / minimum)
                    @ (wt / 2)
                )

            fit = least_squares(
                lambda a: robust((profile0(a) - y) / err), [0, 0.35], bounds=([-0.1, 0], [0.1, 1])
            )
            tests.append(
                dict(period=interval, mean_over_max=minimum, depth=fit.x[1], cost=2 * fit.cost)
            )
    # At a fixed phase lag, bound the required mean/max brightness of
    # any such surface using a prediction-defined within-visit contrast.
    t0 = q.copy()
    t0["mu"] = fraction(t, dt, blur=False)
    pairs = []
    for visit, a in t0.groupby("visit"):
        deep = a.loc[a.mu.idxmax()]
        b = a[(abs(a.t - deep.t) >= 13) & (abs(a.t - deep.t) < 21)]
        if deep.mu < 0.30 or b.empty:
            continue
        other = b.loc[b.mu.idxmin()]
        pairs.append(
            (
                int(visit),
                float(deep.loss - other.loss),
                float(abs(deep.t - other.t)),
                float(np.hypot(deep.error, other.error)),
                float(deep.t),
            )
        )
    x = np.array(sorted(pairs, key=lambda p: p[-1]))
    groups = np.cumsum(np.r_[True, np.diff(x[:, 4]) > 5 * DAY])

    def avg(sel):
        return np.average(x[sel, 1], weights=x[sel, 3] ** -2)

    vals = [avg(groups != g) for g in np.unique(groups)]
    contrast = dict(
        pairs=[r[:4] for r in pairs],
        blocks=len(vals),
        drop=avg(groups > 0),
        largest_allowed_at_half=2 * np.sin(np.pi * x[:, 2].max() / PER) * (1 - V[5]),
        se=max(np.sum(x[:, 3] ** -2) ** -0.5, np.std(vals) * np.sqrt(len(vals) - 1)),
    )
    # Use the measured integer counts throughout. Compare curvature with
    # the same linear nuisance terms removed for every prescribed delay.
    t = z.k.to_numpy() * PER
    obs = z.oc.to_numpy()
    w = 1 / np.hypot(1, 0.5 * (z.hi - z.lo).to_numpy())
    full = 0.5 * DP / PER * t * t

    def score(delay):
        coef = np.polyfit(t / DAY, obs - delay, 1, w=w)
        return np.sqrt(np.average((obs - delay - np.polyval(coef, t / DAY)) ** 2, weights=w * w))

    lt = []
    for frac in [0.5, 1.0]:
        acceleration = frac * c.value * abs(DP / PER)
        for m in [0.1, 0.5, 1.0]:
            a = np.sqrt(GM_sun.value * m / acceleration)
            omega = np.sqrt(GM_sun.value * (1 + m) / a**3)
            delay = (1 - frac) * full - 2 * acceleration / (omega**2 * c.value) * np.sin(
                0.5 * omega * t
            ) ** 2
            lt.append(
                dict(
                    mass=m,
                    fraction=frac,
                    radius_au=a / au.value,
                    period_yr=2 * np.pi / omega / (DAY * 365.25),
                    rms_s=score(delay),
                )
            )
    return dict(surface=tests, contrast=contrast, light_time=lt, quadratic_rms_s=score(full))


def photocenter(q, excise=True):
    """Does the image move during deep fades? Use Gaia AF2-9 one-dimensional windows."""
    from archive import SID, images
    from screen import seq
    from validate import fraction

    visits = images(SID).reindex(target().transit_id)
    pos, charge, scan = [], [], []
    rows = q[q.af.ge(2)].copy()
    for r in rows.itertuples():
        v = visits.iloc[r.visit]
        assert v.g_class == 3 and seq(v.n_samp_al)[r.af] == 12
        pix = seq(v.af19_samples)[6:].reshape(-1, 12)[r.af - 2]
        x = seq(v.sample_pos_al)[r.af] + np.arange(12) * seq(v.sample_size_al)[r.af]
        pos.append(x)
        charge.append(pix)
        scan.append(np.deg2rad(seq(v.scan_pos_angle)[r.af]))
    u, b = np.array(pos), np.array(charge)
    good = np.isfinite(u + b).all(axis=1) & np.isfinite(scan)
    missing = int(sum(~good))
    excursions = []
    for i in np.unique(rows.visit):
        sel = (rows.visit.to_numpy() == i) & good
        if excise and sel.any() and np.ptp(u[sel, 5]) > 500:
            excursions.append(int(i))
            good[sel] = False
    angle, u, b, rows = np.array(scan)[good], u[good], b[good], rows[good]
    assert len(rows) > 0
    loss = fraction(rows.t.to_numpy(), rows.dt.to_numpy(), blur=False)
    design = -np.c_[np.sin(angle), np.cos(angle)] * (loss / (1 - loss))[:, None]
    block = np.cumsum(np.r_[True, np.diff(rows.t.to_numpy()) > 5 * DAY])
    visit = rows.visit.to_numpy()
    for i in np.unique(visit):
        u[visit == i] -= np.median(u[visit == i])

    def fit_center(pixels, width):
        # Positive correlation with an offset Gaussian, fitting a constant
        # under each profile and a free amplitude. No phase-dependent cuts.
        trial = np.arange(-220.0, 221.0, 2.0)
        out = []
        for j in range(0, len(u), 100):
            basis = np.exp(-0.5 * ((u[j : j + 100, None, :] - trial[None, :, None]) / width) ** 2)
            basis -= basis.mean(2, keepdims=True)
            score = (basis * pixels[j : j + 100, None, :]).sum(2) / np.linalg.norm(basis, axis=2)
            out.extend(trial[np.argmax(score, 1)])
        return np.array(out)

    def regress(center, trend):
        x = np.c_[design, center].copy()
        for i in np.unique(visit):
            m = visit == i
            a = np.ones((m.sum(), 1))
            if trend:
                a = np.c_[a, rows.af.to_numpy()[m]]
            x[m] -= a @ np.linalg.lstsq(a, x[m], rcond=None)[0]

        def estimate(g):
            return np.linalg.lstsq(x[g, :2], x[g, 2], rcond=None)[0]

        point = estimate(block > 0)
        v = np.stack([estimate(block != g) for g in np.unique(block)])
        cov = np.cov(v, rowvar=False, bias=True) * (len(v) - 1)
        return dict(
            offset_mas=point.tolist(),
            se_mas=np.sqrt(cov.diagonal()).tolist(),
            cov=cov.tolist(),
            edge=int((abs(center) >= 220).sum()),
        )

    out = {}
    for width in (38, 50, 65):
        center = fit_center(b, width)
        for trend in (False, True):
            out[str(width) + ("_linear" if trend else "_level")] = regress(center, trend)

    # Sensitivity check only. Mix copies of the observed profile separated
    # by 60 mas with equal baseline light, dim just one of the two copies.
    def shifted(dx):
        return np.stack([np.interp(xx - d, xx, yy) for xx, yy, d in zip(u, b, dx)])

    for label, d in [("east", np.sin(angle)), ("north", np.cos(angle))]:
        left, right = shifted(-30 * d), shifted(30 * d)
        fixed = fit_center(0.5 * (left + right), 50)
        eclipse = fit_center((0.5 * left + (0.5 - loss[:, None]) * right) / (1 - loss[:, None]), 50)
        out[label + "_recovery_mas"] = regress(eclipse - fixed, False)["offset_mas"]
    out["windows"] = len(rows)
    out["missing"] = missing
    out["excursions"] = excursions
    out["deep_windows"] = int(sum(loss > 0.2))
    return out


def evaluate():
    q = measured(series(target()))
    d = pd.read_csv(P / "decam.csv")
    z = individual(q)
    result = compare(q, d)
    print("event centres", len(z), sum(z.outer), flush=True)
    print(pd.DataFrame(result).T.round(3))
    field = compare_field(d)
    print("neighbours", field, flush=True)
    models = weights(result)
    print(pd.DataFrame(models).round(5))
    a = outer()
    print(pd.DataFrame(a).round(4))
    out = dict(
        forecasts=result,
        weights=models,
        outer=a,
        field=field,
        center_check=center_check(z),
        alternatives=alternatives(q, z),
        photocenter=photocenter(q),
        all_coordinates=photocenter(q, False),
    )
    (P / "diagnostics.json").write_text(json.dumps(out, indent=2))


def fingerprints():
    """Canonical text for the star only. Ignore row order and transport gzip headers."""
    from hashlib import sha256

    from archive import SID, target

    inputs = {}
    for key, data in [
        ("EPOCH_PHOTOMETRY_CCD", target()),
        ("EPOCH_PHOTOMETRY", pd.read_csv(P / "visits.csv.gz", dtype=str)),
        ("EPOCH_IMAGE", pd.read_csv(P / ("image_" + SID + ".csv.gz"), dtype=str)),
    ]:
        t = data.sort_values("transit_id").to_csv(index=False, lineterminator="\n").encode()
        inputs[key] = dict(rows=len(data), sha256=sha256(t).hexdigest())
    for key in ("nsc", "dates", "neighbor", "sky", "skydate", "skypool", "skycontrol"):
        header, *lines = (P / (key + ".csv")).read_text(encoding="utf-8").splitlines()
        t = ("\n".join([header] + sorted(lines)) + "\n").encode()
        inputs[key] = dict(rows=len(lines), sha256=sha256(t).hexdigest())
    return inputs


def readable(obj, n=0):
    """Keep one object per table row and group long plot arrays for review."""

    def compact(x):
        return json.dumps(x, ensure_ascii=False, allow_nan=False)

    pad = "  " * (n + 1)
    sep = ",\n" + pad
    if isinstance(obj, dict) and obj:
        body = sep.join(compact(str(k)) + ": " + readable(v, n + 1) for k, v in obj.items())
        return "{\n" + pad + body + "\n" + "  " * n + "}"
    if isinstance(obj, list) and len(compact(obj)) > 160:
        if isinstance(obj[0], (list, dict)):
            body = sep.join(
                compact(x) if len(compact(x)) < 900 else readable(x, n + 1) for x in obj
            )
        else:
            body = sep.join(compact(obj[i : i + 12])[1:-1] for i in range(0, len(obj), 12))
        return "[\n" + pad + body + "\n" + "  " * n + "]"
    return compact(obj)


def steady_grid(times, error=10.0, pmin=120.0, pmax=10800.0):
    """All linear ephemerides within error seconds of every supplied center."""
    t = np.sort(np.asarray(times))
    t = t - t[0]
    span = t[-1]
    assert 4 * error < pmin and np.all(np.diff(t) > 2 * error)
    # Each interior point of a clock deviates from the interpolation
    # through the first/last measurements by at most twice the tolerance.
    # At most one integer can do this per endpoint count for this span.
    n = np.arange(
        int(np.ceil((span - 2 * error) / pmax)), int(np.floor((span + 2 * error) / pmin)) + 1
    )
    first, last = int(n[0]), int(n[-1])
    assert span / last > 4 * error
    for center in t[1:-1]:
        pos = n * (center / span)
        n = n[np.abs(pos - np.rint(pos)) * span <= (2 * error + 1e-6) * n]
        if not len(n):
            break
    candidates = []
    for count in n:
        m = np.rint(count * t / span)
        # A common intercept exists iff all intercept intervals overlap
        # pairwise. Intersect the resulting bounds on the period.
        i, j = np.triu_indices(len(t), 1)
        dm = m[j] - m[i]
        if np.any(dm <= 0):
            continue
        diff = t[j] - t[i]
        low = max(pmin, np.max((diff - 2 * error) / dm))
        high = min(pmax, np.min((diff + 2 * error) / dm))
        if low <= high + 1e-10:
            candidates.append([int(count), float(low), float(high)])
    return dict(ends=[first, last], n=last - first + 1, feasible=candidates)


def clock_checks(table):
    # Independent per-visit fits. Do not read the published cycle numbers.
    c = pd.read_csv(P / "centres.csv", usecols=["t", "visit", "lo", "hi"]).sort_values("t")
    t = c.t.to_numpy()
    assert len(t) == 14
    data = pd.DataFrame(table)
    # For simultaneous tests allow 25 s for *all* centers. The WFI inputs
    # are individual faint frame midpoints, with no cycle or phase input.
    w = data[data.keep & (data.relative < 0.90)]
    raw = w.t.to_numpy()
    check = steady_grid(np.arange(15) * 381.859 + np.sin(np.arange(15)), 2)
    assert [v[0] for v in check["feasible"]] == [14, 28, 42]
    out = dict(gaia={}, deletions={}, simulated=check, frames=w.i.tolist())
    for err in [5.0, 10.0, 15.0, 20.0, 25.0]:
        out["gaia"][str(err)] = steady_grid(t, err)
    for j in range(len(t)):
        out["deletions"][str(int(c.visit.iloc[j]))] = steady_grid(np.delete(t, j), 10.0)
    out["joint"] = steady_grid(np.r_[t, raw], 25.0)
    out["joint_two"] = steady_grid(np.r_[t, data.nsmallest(2, "relative").t.values], 25.0)
    out["long"] = steady_grid(t, 30.0, 180.0, 10800.0)
    return out


def wfi_joint(record):
    """Conditional timing fits using a single WFI epoch, never 80 independent clocks."""
    z = pd.read_csv(P / "centres.csv").sort_values("t")
    b = pd.DataFrame(record["table"]).query("keep")
    phase = record["phase_fit"]
    point = (phase["center_bjd"] - 2459000.5) * DAY
    k = int(distances(np.array([point]), E, PER, DP)[1][0])
    assert k == int(b.cycle.iloc[len(b) // 2])
    cycles = np.r_[k, z.k.values]
    t = cycles * PER
    y = np.r_[point - (E + k * PER), z.oc.values]
    nominal = np.hypot(1.0, 0.5 * (z.hi - z.lo).values)
    out = dict(k=k, oc=y[0], years=(t[-1] - t[0]) / 31557600, absolute_clock={})
    for slack in [1.0, 5.0, 15.0]:
        err = np.r_[np.hypot(max(phase["jack"], 2.0), slack), nominal]
        w = 1 / err

        def fit(keep):
            a = np.polyfit(cycles[keep] / 1e5, y[keep], 2, w=w[keep])
            return float(2 * a[0] / (1e10 * PER))

        group = np.cumsum(np.r_[True, np.diff(t) > DAY])

        def rms(delay):
            model = np.polyval(np.polyfit(t / DAY, y - delay, 1, w=w), t / DAY)
            r = y - delay - model
            return dict(
                wrms=np.sqrt(np.average(r * r, weights=w * w)),
                chi2=np.sum((r * w) ** 2),
                at_wfi=r[0],
            )

        full = 0.5 * DP / PER * t**2
        body = []
        for f in [0.5, 1.0]:
            acc = f * c.value * abs(DP / PER)
            for mass in [0.1, 0.5, 1.0]:
                a = np.sqrt(GM_sun.value * mass / acc)
                omega = np.sqrt(GM_sun.value * (1 + mass) / a**3)
                delay = (1 - f) * full - 2 * acc / (omega**2 * c.value) * np.sin(
                    0.5 * omega * t
                ) ** 2
                body.append(dict(fraction=f, mass=mass, au=a / au.value, **rms(delay)))
        variants = []
        for step in [-2, -1, 0, 1, 2]:
            trial = cycles.copy()
            trial[0] += step
            r = y.copy()
            r[0] -= step * PER
            for deg in [1, 2]:
                a = np.polyfit(trial / 1e5, r, deg, w=w)
                variants.append(
                    dict(
                        shift=step,
                        degree=deg,
                        wrms=float(
                            np.sqrt(
                                np.average((r - np.polyval(a, trial / 1e5)) ** 2, weights=w * w)
                            )
                        ),
                    )
                )
        out["absolute_clock"][str(slack)] = dict(
            error=err[0],
            dp=fit(group > 0),
            neighbours=variants,
            omit=[fit(group != g) for g in np.unique(group)],
            linear=rms(0.0),
            quadratic=rms(full),
            body=body,
        )
    return out


def wfi_alias_test(table, grid):
    from validate import wfi_project

    q = pd.DataFrame(table).query("keep")
    t, y, dt, e = [q[k].to_numpy() for k in ["t", "relative", "dt", "err"]]
    clean = wfi_project(t, e)
    loss = clean(1 - y)

    def gain(x):
        v = clean(x)
        return np.maximum(v @ loss, 0) ** 2 / np.maximum(np.sum(v * v, axis=-1), 1e-20)

    def rival(p):
        # Give each surviving steady alias a free phase, amplitude and a choice of widths.
        d = (t - t[0] + p / 2) % p - p / 2
        x = (d[None, :] - np.arange(0, p, 0.25)[:, None] + p / 2) % p - p / 2
        return max(
            float(np.max(gain((ndtr((x + dt / 2) / s) - ndtr((x - dt / 2) / s)) / dt)))
            for s in [4.0, 7.3315, 12.0]
        )

    alias = [
        dict(seconds=0.5 * (a + b), gain=rival(0.5 * (a + b)))
        for n, a, b in grid["joint"]["feasible"]
    ]

    def nuisance(b):
        coef = np.linalg.lstsq(b, loss, rcond=None)[0]
        return float(loss @ loss - np.sum((loss - b @ coef) ** 2))

    # Three independent offsets for the four successive frame numbers.
    frame = (q.i.values - 1) % 4
    b = clean(np.eye(4)[frame, :3].T).T
    f = clean(q.pred.values)
    fixed = gain(q.pred.values)
    return dict(
        steady_aliases=alias,
        cadence=nuisance(b),
        fixed=float(fixed),
        additional=nuisance(np.column_stack([b, f])) - nuisance(b),
        faintest=q.nsmallest(8, "relative").i.tolist(),
        above=q[q.pred > 0.08].i.tolist(),
    )


def wfi_parity(record):
    """Secondary shape test. Optimize a single phase under equal depths before splitting."""
    q = pd.DataFrame(record["table"]).query("keep")
    t, dt, y, e = [q[k].values for k in ["t", "dt", "relative", "err"]]
    d, k = distances(t, E, PER, DP)
    phase = record["phase_fit"]
    group = np.floor((t - t[0]) / 960).astype(int)

    def fit(use, lag):
        a = fraction(t, dt, shift=lag, blur=False)
        odd = (k % 2) == 1
        X = np.column_stack([np.ones_like(t), (t - t.mean()) / 3600, -a * odd, -a * (~odd)])
        x = X[use] / e[use, None]
        r = y[use] / e[use]
        b = np.linalg.lstsq(x, r, rcond=None)[0]
        A = np.c_[x[:, :2], x[:, 2:].sum(1)]
        h = np.linalg.lstsq(A, r, rcond=None)[0]
        chi2 = np.sum((x @ b - r) ** 2)
        diff = np.array([0.0, 0.0, 1.0, -1.0])
        return dict(
            odd=b[2],
            even=b[3],
            delta=b[2] - b[3],
            formal=np.sqrt(diff @ np.linalg.inv(x.T @ x) @ diff)
            * max(1, np.sqrt(chi2 / (len(x) - 4))),
            equal=h[2],
            error=np.sqrt(np.linalg.inv(A.T @ A)[2, 2]),
            chi2=chi2,
            extra=np.sum((A @ h - r) ** 2) - chi2,
        )

    best = fit(group >= 0, phase["lag"])
    jk = [fit(group != g, r["lag"]) for g, r in zip(np.unique(group), phase["slices"])]
    for param in ["equal", "delta"]:
        best[param + "_jack"] = np.std([c[param] for c in jk]) * np.sqrt(len(jk) - 1)
    return dict(fitted=best, fixed=fit(group >= 0, 0.0), omit=jk)


def wfi_summary():
    from archive import WFI
    from rivals import wfi_predict

    results = json.loads((WFI / "test.json").read_bytes())
    primary = results["sky_primary"]
    table = primary["table"]
    grid = clock_checks(table)
    tests = dict(
        grid=grid,
        fit=wfi_joint(primary),
        cadence=wfi_alias_test(table, grid),
        parity=wfi_parity(primary),
    )
    # The public evidence retains every family, case and covariance result
    # for the largest run, and family-level scores for both smaller runs.
    smaller = {}
    for power, seed in [(9, 3837), (11, 798), (12, 3999)]:
        z = wfi_predict(table, power, seed)
        print(
            power,
            {k: round(float(v["score"]["0_1_1"]["gain"]), 3) for k, v in z.items()},
            flush=True,
        )
        if power < 12:
            smaller[str(power)] = {k: v["score"] for k, v in z.items()}
    out = dict(photometry=results, checks=tests, forecast=z, convergence=smaller)
    (P / "rats.json").write_text(json.dumps(out, allow_nan=False, indent=2))


def summary():
    # Each section records a different test. The model weights are conditional
    # sensitivity analyses and must not be multiplied together.
    out = {
        name: json.loads((P / (name + ".json")).read_text())
        for name in (
            "diagnostics",
            "physical",
            "repeat",
            "convergence",
            "light",
            "ultraviolet",
            "spin",
            "figure",
            "forecast",
            "timetable",
            "ensembles",
            "image_scores",
            "rats",
        )
    }
    q = pd.read_csv(P / "periods.csv")
    timing = pd.read_csv(P / "centres.csv")
    out["inputs"] = fingerprints()
    out["checks"] = json.loads((pd.read_csv(P / "checks.csv")).to_json(orient="records"))
    out["centres"] = timing[["visit", "k", "oc", "lo", "hi"]].round(5).to_dict("records")
    out["representatives"] = {
        label: item.to_dict()
        for label, item in [
            ("lowest_cost", q.iloc[0]),
            ("other", q[~q.same_family].iloc[0]),
            ("steady", q[q.dp == 0.0].iloc[0]),
            ("local", q[q.dp.eq(0.0) & (abs(q.p - PER) < 0.0006)].iloc[0]),
        ]
    }
    v = pd.read_csv(P / "injections.csv")
    n = pd.read_csv(P / "nulls.csv")
    assert len(v) == 672 and len(n) == 128
    out["injections_by_lower_bound_minutes"] = (
        v.groupby("low")[["repeated", "eligible", "correct"]].sum().to_dict("index")
    )
    out["eight_days"] = v[v.days >= 8].groupby("low").correct.agg(["size", "sum"]).to_dict("index")
    out["scrambles"] = dict(
        count=len(n),
        best=n.gain.max(),
        observed=float(pd.read_csv(P / "cycles.csv").gain.max()),
        gains=n.gain.round(6).tolist(),
    )
    (HERE / "evidence.json").write_text(readable(out) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    import sys

    if "wfi" in sys.argv:
        wfi_summary()
    elif "summary" in sys.argv:
        summary()
    else:
        evaluate()
