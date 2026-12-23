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
    # Change the pilot and integration scrambles independently. Keep cell
    # scores too: the family mean can hide a missed arrival-time mode.
    smaller, audit = {}, {}
    for power, seed, pilot in [(9, 3837, 59847), (11, 798, 51253), (12, 3999, 7919)]:
        z = wfi_predict(table, power, seed, pilot)
        print(
            power,
            {k: round(float(v["score"]["0_1_1"]["gain"]), 3) for k, v in z.items()},
            flush=True,
        )
        audit[str(power)] = dict(seed=seed, pilot_seed=pilot)
        if power < 12:
            smaller[str(power)] = {k: v["score"] for k, v in z.items()}
            audit[str(power)]["gains"] = {
                fam: {
                    tag: {k: c["gain"] for k, c in block["case"].items()}
                    for tag, block in rec["blocks"].items()
                }
                for fam, rec in z.items()
            }
    # Retrospective regression fixtures for the two formerly missed modes.
    ref = z["local"]["blocks"]["cos_campaign"]
    assert abs(ref["case"]["0_1_1"]["gain"] - 40.87) < 0.5
    assert abs(z["steady"]["score"]["15_1_1"]["gain"] - 3.97) < 0.5
    for block, key in [(ref, "0"), (z["steady"]["blocks"]["gauss_semester"], "15")]:
        check = block["arrival"][key]
        assert abs(check["peak_s"] - check["posterior_mean_s"]) < 3
        assert abs(check["fixed_shape_gain"] - check["half_grid_gain"]) < 0.01
    out = dict(photometry=results, checks=tests, forecast=z, convergence=smaller, integration=audit)
    (P / "rats.json").write_text(json.dumps(out, allow_nan=False, indent=2))


def wfi_match(z, n):
    # Form the blur estimate and the injection library from disjoint stars.
    from scipy.fft import ifftshift, irfft2, rfft2

    y, x = np.mgrid[-20:21, -20:21]
    r = np.hypot(x, y)
    refs = z[:, n:].copy()
    refs /= np.sum(refs[..., r <= 9], axis=-1)[..., None, None]
    psf = np.median(refs[:, ::2], axis=1) * np.clip((15 - r) / 4, 0, 1)
    psf /= psf.sum((1, 2))[:, None, None]
    blur = np.exp(-0.5 * (r / 3.8) ** 2)
    H = rfft2(ifftshift(psf, axes=(-2, -1)))
    G = rfft2(ifftshift(blur / blur.sum()))
    kernel = G * np.conj(H) / (abs(H) ** 2 + 0.0001)
    z = z.copy()
    z[:, n:] = refs
    for k in range(len(z)):
        z[k] = irfft2(rfft2(z[k]) * kernel[k], s=(41, 41))
    return z[:, :n], z[:, n + 1 :: 2]


def wfi_peak(v):
    # Maximum of a Gaussian matched filter with local parabolic interpolation.
    from scipy.ndimage import gaussian_filter

    v = gaussian_filter(v, (0, 3.8, 3.8))
    j, i = np.unravel_index(v[:, 10:31, 10:31].reshape(len(v), -1).argmax(1), (21, 21))
    j, i = j + 10, i + 10
    k = np.arange(len(v))

    def sub(x, y, z):
        # Keep boundary failures in the tail.
        return np.clip(0.5 * (x - z) / np.minimum(-1e-15, x + z - 2 * y), -0.5, 0.5)

    dx = sub(v[k, j, i - 1], v[k, j, i], v[k, j, i + 1])
    dy = sub(v[k, j - 1, i], v[k, j, i], v[k, j + 1, i])
    return np.column_stack([i + dx - 20, j + dy - 20])


def wfi_maps(cal, order=1, omit=None):
    t, dt = cal.t.to_numpy(), cal.dt.to_numpy()
    x = (t - t.mean()) / 3600
    d = fraction(t, dt, blur=False)
    keep = np.floor((t - t[0]) / 960) != omit if omit is not None else np.ones(len(t), bool)
    A = np.column_stack([x**j for j in range(order + 1)] + [-d])
    W = np.linalg.pinv(A * keep[:, None])
    # Evaluate the baseline with the same effective dates as the lost light.
    return np.stack([(-d * W[-1]) @ A[:, :-1] @ W[:-1], W[-1]])


def wfi_offsets(cal, ids, img, library, order):
    # Each column has a different disk occultation. The false companion contributes
    # half the light. Alter the signal but retain all of the faint star's noise.
    from scipy.ndimage import shift

    t = cal.t.to_numpy()
    n = len(ids)
    rng = np.random.default_rng(22626)
    d = distances(t, *seal["epoch"])[0]
    r = np.hypot(
        rng.uniform(0.12, 0.25, n),
        rng.uniform(0.045, 0.056, n)
        * (
            d[:, None, None]
            + cal.dt.to_numpy()[:, None, None] * ((np.arange(61)[None, :, None] + 0.5) / 61 - 0.5)
        ),
    )
    r = np.minimum(1, r)
    loss = (np.arccos(r) - r * np.sqrt(1 - r * r)).mean(axis=1) / np.pi
    W = wfi_maps(cal, order)

    def project(v):
        return np.einsum("at,tnyx->anyx", W, v, optimize=True)

    def move(v, delta):
        return np.stack(
            [
                shift(x, (0, dy, dx), order=3, mode="constant")
                for x, (dx, dy) in zip(v.transpose(1, 0, 2, 3), delta)
            ],
            axis=1,
        )

    y, x = np.mgrid[-20:21, -20:21]
    flux = np.median(np.sum(img[..., np.hypot(x, y) <= 9], axis=-1), axis=0)
    base = project(img / flux[None, :, None, None])
    donor = library[:, np.arange(n) % library.shape[1]]
    constant = project(0.5 * donor)
    variable = constant - project(donor * loss[:, :, None, None])
    delta = wfi_peak(base[0]) - wfi_peak(constant[0])
    residual = base - move(constant, delta)
    out = {}
    for radius in [0, 0.5, 1.0]:
        for a, b in [(0, 0)] if radius == 0 else [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            injected = residual + move(variable, delta + np.array([a, b]) * radius / 0.238)
            center = (wfi_peak(injected[1]) - wfi_peak(injected[0])) * [-0.238, 0.238]
            out[f"{-a * radius:g},{b * radius:g}"] = center.round(6).tolist()
    return out


def wfi_lost(cal, img, order):
    t = cal.t.to_numpy()
    groups = np.unique(np.floor((t - t[0]) / 960))

    def one(omit):
        W = wfi_maps(cal, order, omit)
        maps = np.einsum("at,tyx->ayx", W, img)
        q = wfi_peak(maps)
        return (q[1] - q[0]) * [-0.238, 0.238]

    v = one(None)
    jack = np.array([one(k) for k in groups])
    return dict(
        en=v.tolist(),
        radial=float(np.linalg.norm(v)),
        blocks=jack.tolist(),
        se=(jack.std(0) * np.sqrt(len(groups) - 1)).tolist(),
    )


def wfi_motion(cal, img):
    # Estimate any curved drift from the out-of-dip images alone.
    t = cal.t.to_numpy()
    u = (t - t.mean()) / 3600
    ok = fraction(t, cal.dt.to_numpy(), blur=False) < 0.001
    xy = wfi_peak(img.reshape(-1, 41, 41)).reshape(len(t), -1, 2) * [-0.238, 0.238]
    A = np.column_stack([np.ones_like(u), u, u * u])
    path = (A @ np.linalg.lstsq(A[ok], xy[ok].reshape(ok.sum(), -1), rcond=None)[0]).reshape(
        xy.shape
    )
    delta = path[-1] - path[0]
    leakage = np.einsum("t,tnj->nj", wfi_maps(cal)[1], path)
    return dict(
        n=int(ok.sum()), end_minus_start=delta.round(6).tolist(), leakage=leakage.round(6).tolist()
    )


def locate_wfi(show):
    from archive import SID, WFI
    from decam import wfi_positions

    cal, ids, refs, z = wfi_positions(show)
    n = len(ids) - int(show)
    img, lib = wfi_match(z, len(ids))
    motion = wfi_motion(cal, img)
    data = dict(
        controls=ids[:n],
        reference=refs[::2],
        donors=refs[1::2],
        order="east, north in arcseconds",
        motion=motion,
        models={},
    )
    for order in [1, 2]:
        key = "linear" if order == 1 else "quadratic"
        offsets = wfi_offsets(cal, ids[:n], img[:, :n], lib, order)
        path = WFI / f"blend_{key}.json"
        std = np.std(offsets["0,0"], axis=0, ddof=1)
        model = dict(field_std=std.tolist(), offsets=offsets)
        data["models"][key] = model
        if not show:
            path.write_text(json.dumps(model, allow_nan=False))
            print(key, n, std)
            continue
        assert ids[-1] == SID
        # Require recovery of the control results before measuring missing light.
        check = json.loads(path.read_bytes())
        assert offsets.keys() == check["offsets"].keys()
        for j, v in offsets.items():
            np.testing.assert_allclose(v, check["offsets"][j], atol=2e-6)
        result = wfi_lost(cal, img[:, -1], order)
        result["adopted"] = np.maximum(std, result["se"]).tolist()
        result["larger"] = {
            j: int((np.linalg.norm(v, axis=1) > result["radial"]).sum()) for j, v in offsets.items()
        }
        model["target"] = result
        print(key, result["en"], result["adopted"], result["larger"])
    if show:
        (P / "localization.json").write_text(json.dumps(data, allow_nan=False))


def wfi_orbit(t, y, w, dp, inside, mass, periods):
    """Fit a circular outer orbit, allowing all phases and inclinations."""
    # The two time-delay coefficients occupy a disk. At the boundary the
    # line of sight is in the orbital plane. Remove epoch and slope analytically.
    omega = 2 * np.pi / (periods * 31557600)
    a = (GM_sun.value * (mass + inside) / omega**2) ** (1 / 3)
    cap = a * mass / (mass + inside) / c.value
    u = np.column_stack([np.ones(len(t)), t / 31557600]) * w[:, None]
    proj = np.eye(len(t)) - u @ np.linalg.pinv(u)
    data = proj @ (w * (y - 0.5 * dp / PER * t * t))
    phase = omega[:, None] * t
    B = np.stack([1 - np.cos(phase), np.sin(phase) - phase], axis=2)
    B = proj @ (B * w[None, :, None])
    # Solve constrained least squares in the two principal directions.
    vals, vec = np.linalg.eigh(B.transpose(0, 2, 1) @ B)
    f = (B @ vec).transpose(0, 2, 1) @ data
    lo = np.zeros_like(cap)
    hi = np.linalg.norm(f, axis=1) / cap
    for _ in range(54):
        mid = (hi + lo) * 0.5
        exceed = np.linalg.norm(f / (vals + mid[:, None]), axis=1) > cap
        lo = np.where(exceed, mid, lo)
        hi = np.where(exceed, hi, mid)
    coef = np.einsum("ijk,ik->ij", vec, f / (vals + hi[:, None]))
    residual = data - np.einsum("ijk,ik->ij", B, coef)
    rms = np.linalg.norm(residual, axis=1) / np.linalg.norm(w)
    return dict(
        years=periods,
        au=a / au.value,
        coef=coef,
        sin_i=np.linalg.norm(coef, axis=1) / cap,
        wrms=rms,
        at_wfi=residual[:, 0] / w[0],
        chi2=np.sum(residual**2, axis=1),
    )


def outer_series(b, t, y, w, dp, cycles):
    a, z = b["coef"].T[:, :, None]
    omega = 2 * np.pi / (b["years"][:, None] * 31557600)

    def model(x):
        u = x * omega
        return 0.5 * dp / PER * x**2 + a * (1 - np.cos(u)) + z * (np.sin(u) - u)

    A = np.column_stack([np.ones(len(t)), t / 31557600])
    poly = np.linalg.pinv(A * w[:, None]) @ ((y - model(t)) * w).T
    xp = cycles * PER
    return poly[0, :, None] + poly[1, :, None] * xp / 31557600 + model(xp) - 0.5 * DP / PER * xp**2


def wfi_decam(cal, offset, floor, pred=None):
    t, dt, y, e = [cal[k].to_numpy() for k in ["t", "dt", "flux", "error"]]
    if pred is None:
        pred = fraction(t, dt, shift=offset, blur=False)
    score = np.zeros(len(pred))
    for b in cal.band.unique():
        idx = cal.band.to_numpy() == b
        night = cal.campaign.to_numpy()[idx]
        norm = np.median(y[idx & cal.catalog.to_numpy()])
        cov = np.diag(e[idx] ** 2) + (norm * floor) ** 2 * np.equal.outer(night, night)
        M = np.linalg.inv(cov)
        g = 1 - pred[:, idx]
        q = y[idx]
        res = q - g * ((g @ M @ q) / np.sum((g @ M) * g, axis=1))[:, None]
        score += np.sum((res @ M) * res, axis=1)
    return score, pred


def wfi_match_flux(gaia, rats, delta):
    g, t, y, e = [
        gaia.t.to_numpy(),
        gaia.dt.to_numpy(),
        gaia.loss.to_numpy(),
        gaia.error.to_numpy(),
    ]
    pred = V[5] + (1 - V[5]) * fraction(
        g[None, :], t[None, :], shift=delta[:, : len(g)], blur=False
    )
    gc = np.sum(robust((y - pred) / e) ** 2, axis=1)
    x, dt, y, e = [rats[a].to_numpy() for a in ["t", "dt", "relative", "err"]]
    Q = np.linalg.qr(np.column_stack((np.ones_like(x), x - x.mean())) / e[:, None])[0]
    A = (fraction(x[None, :], dt[None, :], shift=delta[:, len(g) :], blur=False) - 1 + y) / e
    wc = np.sum((A - (A @ Q) @ Q.T) ** 2, axis=1)
    return gc, wc


def outer_grid():
    # Test existence, without attaching probabilities to fitted counterexamples.
    z = pd.read_csv(P / "centres.csv").sort_values("t")
    rec = json.loads((P / "rats.json").read_bytes())
    q = rec["checks"]["fit"]
    s = json.loads((P / "light.json").read_bytes())["solutions"]
    models = [
        x
        for x in s
        if x["av"] == 0.25
        and x["skymapper"]
        and not x["drift"]
        and x["atmospheres"] == ["DA", "DA"]
    ]
    assert len(models) == 2
    ga = measured(series(target()))
    rs = pd.DataFrame(rec["photometry"]["sky_primary"]["table"])
    cycles = distances(np.r_[ga.t.values, rs.t.values], E, PER, DP)[1]
    cal = (
        pd.DataFrame(json.loads((P / "image_scores.json").read_bytes())["target"])
        .query("source=='instcal' & ap=='seeing' & nref>=10")
        .sort_values("t")
    )
    k = distances(cal.t.to_numpy(), E, PER, DP)[1]
    assert len(k) == 31
    gc, wc = wfi_match_flux(ga, rs, np.zeros((1, len(cycles))))
    ref = [gc[0], wc[0]] + [wfi_decam(cal, np.zeros((1, len(k))), f)[0][0] for f in [0, 0.05]]
    rows = []
    trials = [
        (3500, 5.0, [0.1, 0.5, 1.0, 1.35, 3.0, 10.0]),
        (7000, 5.0, [1.0]),
        (3500, 1.0, [1.0]),
        (3500, 15.0, [1.0]),
    ]
    for n, slack, masses in trials:
        for step in range(-2, 3):
            t = np.r_[q["k"] + step, z.k.to_numpy()] * PER
            y = np.r_[q["oc"] - step * PER, z.oc.to_numpy()]
            w = (
                1
                / np.r_[
                    q["absolute_clock"][str(slack)]["error"],
                    np.hypot(1.0, 0.5 * (z.hi - z.lo).values),
                ]
            )
            for model in models:
                dp = model["dp"]
                for mass in masses:
                    b = wfi_orbit(t, y, w, dp, sum(model["mass"]), mass, np.geomspace(1, 500, n))
                    D = outer_series(b, t, y, w, dp, k)
                    f0, drop = wfi_decam(cal, D, 0.0)
                    f5, _ = wfi_decam(cal, D, 0.05)
                    # Select trials using centers only, or centers and DECam.
                    # Check all Gaia and WFI fluxes on these exact curves.
                    scores = [b["chi2"], b["chi2"] + f0, b["chi2"] + f5]
                    j = np.array([np.argmin(x) for x in scores])
                    take = {u: v[j] for u, v in b.items()}
                    G, W = wfi_match_flux(ga, rs, outer_series(take, t, y, w, dp, cycles))
                    for i, ix in enumerate(j):
                        rows.append(
                            [
                                n,
                                slack,
                                model["mult"],
                                mass,
                                step,
                                ["centers", "joint", "floor"][i],
                                *[b[u][ix] for u in ["years", "au", "sin_i"]],
                                *b["coef"][ix],
                                b["wrms"][ix],
                                b["chi2"][ix],
                                G[i],
                                W[i],
                                f0[ix],
                                f5[ix],
                                drop[ix, -3],
                            ]
                        )
    fields = "grid clock_s mult mass step selection yr au sin_i cos_s sin_s wrms centers_chi2 gaia_cost wfi_chi2 decam_chi2 decam_floor_chi2 loss_apr2023".split()
    out = dict(fields=fields, rows=rows, reference_gaia_wfi_decam_floor=ref)
    out["third_light"] = third_light(models, pd.DataFrame(rows, columns=fields), cal, ga, rs, z, q)
    (P / "triple.json").write_text(json.dumps(out, allow_nan=False))
    return pd.DataFrame(rows, columns=fields)


def third_light(models, rows, cal, ga, rs, z, q):
    """Could the 22-year counterexample be faint enough, with plausible eclipses?"""
    from scipy.optimize import brentq

    from physical import area, atmospheres

    da = atmospheres()["DA"]
    test = rows.query(
        "grid==3500 and clock_s==5 and step==1 and mult==1 and selection=='joint' and mass in [0.5,1.]"
    )
    tt = np.r_[ga.t, rs.t, cal.t]
    span = np.r_[ga.dt, rs.dt, cal.dt]
    d, k = distances(tt, E, PER, DP)
    gaia = slice(0, len(ga))
    wfi = slice(len(ga), len(ga) + len(rs))
    subsamples = np.arange(241) / 241 + 0.5 / 241 - 0.5
    out = []
    for b in [None, *test.itertuples()]:
        mult = 2 if b is None else 1
        s = next(m for m in models if m["mult"] == mult)
        shift = 0.0
        l3 = np.zeros(3)
        example = dict(mult=mult)
        if b is not None:
            phase = {"years": np.array([b.yr]), "coef": np.array([[b.cos_s, b.sin_s]])}
            t = np.r_[q["k"] + b.step, z.k.values] * PER
            y = np.r_[q["oc"] - b.step * PER, z.oc.values]
            w = (
                1
                / np.r_[
                    q["absolute_clock"]["5.0"]["error"], np.hypot(1.0, 0.5 * (z.hi - z.lo).values)
                ]
            )
            shift = outer_series(phase, t, y, w, s["dp"], k)[0]
            temp = np.log10(4500.0)
            gravity = brentq(lambda h: da((h, temp))[0] - b.mass, 7.0, 9.0)
            f = da((gravity, temp))
            mag = f[1:4] + 5 * np.log10(100 / s["parallax"]) + np.array([0.835, 1.139, 0.65]) * 0.25
            l3 = 1 / (1 + 10 ** (0.4 * (mag - s["apparent"][:3])))
            example.update(
                mass=b.mass,
                gravity=gravity,
                age_gyr=f[-1] / 1e9,
                mag=mag.tolist(),
                share=l3.tolist(),
            )
        x, y = np.array(s["radii_km"]) / s["separation_km"]
        phi = (
            2
            * np.pi
            * ((d + (k % mult) * PER - shift)[:, None] + span[:, None] * subsamples)
            / (mult * PER)
        )
        sep = np.hypot(np.sin(phi), np.cos(np.deg2rad(s["angle_deg"])) * np.cos(phi))
        overlap = area(sep, x, y) / np.pi
        scores = []
        for color in range(3):
            h = s["fraction"][color]
            loss = (1 - l3[color]) * np.mean(
                overlap * np.where(np.cos(phi) > 0, h / x**2, (1 - h) / y**2), axis=1
            )
            g = dev(ga, V[5] + (1 - V[5]) * loss[gaia])
            W = np.column_stack([np.ones(len(rs)), rs.t - rs.t.mean()]) / rs.err.to_numpy()[:, None]
            resid = (rs.relative.to_numpy() - 1 + loss[wfi]) / rs.err.to_numpy()
            chi = np.sum((resid - W @ np.linalg.lstsq(W, resid, rcond=None)[0]) ** 2)
            penalties = [
                wfi_decam(cal, None, f, loss[None, -len(cal) :])[0][0] for f in (0.0, 0.05)
            ]
            scores.append([g, chi, *penalties])
        out.append(dict(**example, costs=scores))
    return out


def lpc_frames(f, src):
    from astropy.time import Time

    def v(col):
        return np.repeat(f[col].to_numpy(float), 10)

    def parse(col):
        return np.fromstring(
            ",".join(f[col].str[1:-1]).replace("true", "1").replace("false", "0"), sep=","
        )

    tcb = (parse("obs_time_tcb") + v("obs_time_bary_corr")) * 1e-9
    theta = np.deg2rad(parse("scan_pos_angle"))
    y = parse("centroid_pos_al")
    e = np.hypot(parse("centroid_pos_error_al"), v("agis_source_excess_noise"))
    u = parse("used_by_agis_al").astype(bool)
    series = pd.DataFrame(
        dict(
            visit=np.repeat(np.arange(len(f)), 10),
            af=np.tile(np.arange(10), len(f)),
            tcb=tcb,
            dt=tcb / 31557600 + 2010 - src.ref_epoch,
            s=np.sin(theta),
            c=np.cos(theta),
            pa=v("parallax_factor_al"),
            color=parse("colour_factor_al"),
            y=y,
            e=e,
            use=u,
            flag=parse("ccd_proc_flags").astype(int),
        )
    )
    good = (
        np.isfinite(series[["tcb", "s", "c", "color", "pa", "y", "e"]]).all(axis=1)
        & (series.e > 0)
        & (series.af > 0)
    )
    assert not np.any(u & ~good)
    a = series[good].sort_values("tcb").reset_index(drop=True)
    a["time"] = (
        Time(2455197.5, a.tcb.to_numpy() / DAY, format="jd", scale="tcb").tdb
        - Time(2459000.5, format="jd", scale="tdb")
    ).to_value("s")
    a["loss"] = fraction(a.time.to_numpy(), np.full(len(a), 4.42), blur=False)
    return a


def lpc_base(d):
    return np.column_stack([d.s, d.c, d.s * d.dt, d.c * d.dt, d.pa, d.color])


def lpc_geometry(d):
    # Offset of the source that loses light, relative to the system photocenter.
    return -np.column_stack([d.s, d.c]) * (d.loss / (1 - d.loss)).to_numpy()[:, None]


def lpc_inputs(d, mode):
    e = d.e.to_numpy()
    y = d.y.to_numpy()
    x = lpc_base(d)
    if mode == "all":
        # Keep the rejected positions as a sensitivity test, with bounded influence.
        r = d[d.use]
        b = np.linalg.lstsq(
            lpc_base(r) / r.e.to_numpy()[:, None], (r.y / r.e).to_numpy(), rcond=None
        )[0]
        e = np.maximum(e, np.abs(y - x @ b) / 4)
    if mode == "color":
        x = np.column_stack([x, d.loss, d.color * d.loss])
    if mode in ("levels", "slopes"):
        # Remove local nuisance terms from the observations AND signal columns.
        a = np.column_stack([lpc_geometry(d), y]) / e[:, None]
        for idx in d.groupby("visit").indices.values():
            h = (
                np.ones((len(idx), 1))
                if mode == "levels"
                else np.column_stack([np.ones(len(idx)), d.af.values[idx]])
            )
            h = h / e[idx, None]
            a[idx] -= h @ np.linalg.lstsq(h, a[idx], rcond=None)[0]
        return a[:, :2], a[:, 2], np.zeros((2, 2))
    X = np.column_stack([x, lpc_geometry(d)]) / e[:, None]
    penalty = np.zeros((X.shape[1], X.shape[1]))
    penalty[5, 5] = 0.085**-2
    return X, y / e, penalty


def lpc_measure(data, mode):
    q = data if mode == "all" else data[data.use]
    if mode == "clean":
        q = q[(q.flag == 0) & (q.af > 1)]
    X, y, prior = lpc_inputs(q, mode)
    A = X.T @ X + prior
    b = X.T @ y
    C = np.linalg.inv(A)
    est = C @ b
    residual = y - X @ est
    scale = max(1.0, np.sqrt(residual @ residual / (len(y) - len(est))))
    formal = np.sqrt(np.diag(C)[-2:]) * scale
    t = q.time.to_numpy() / DAY
    err = []
    for block in (np.cumsum(np.r_[True, np.diff(t) > 5]), np.floor(t / 182.625)):
        shifts = []
        for j in np.unique(block):
            ii = block == j
            normal = A - X[ii].T @ X[ii]
            shifts.append(np.linalg.solve(normal, b - X[ii].T @ y[ii])[-2:])
        err.append(np.std(shifts, axis=0) * np.sqrt(len(shifts) - 1))
    return dict(
        n=len(q),
        deep=int((q.loss > 0.2).sum()),
        deep_visits=int(q.loc[q.loss > 0.2, "visit"].nunique()),
        max_depth=q.loss.max(),
        offset=est[-2:].tolist(),
        formal=formal.tolist(),
        group=err[0].tolist(),
        season=err[1].tolist(),
        se=np.max([formal, *err], axis=0).tolist(),
    )


def lpc_catalog(f, src, q):
    d = q[q.use]
    h = np.vstack([lpc_base(d) / d.e.to_numpy()[:, None], np.r_[np.zeros(5), 1 / 0.085]])
    y = np.r_[(d.y / d.e).to_numpy(), 0.0]
    beta = np.linalg.lstsq(h, y, rcond=None)[0]
    delta = beta[2:] - [
        src.pmra,
        src.pmdec,
        src.parallax,
        float(f.nu_eff_used_in_astrometry.iloc[0]) - src.pseudocolour,
    ]
    return dict(
        n=len(d),
        delta=delta.tolist(),
        position=beta[:2].tolist(),
        catalog=int(src.astrometric_n_good_obs_al),
    )


def lpc_inject(q, angle):
    # A 40 mas equal-light pair. Alternate the direction among comparison stars.
    # Approximate clipping is a stress test, not a simulation of AGIS.
    d = q[q.use].copy()
    truth = 20 * np.array([np.cos(angle), np.sin(angle)])
    h = lpc_base(d)
    d["y"] += lpc_geometry(d) @ truth
    b = np.linalg.lstsq(h / d.e.to_numpy()[:, None], (d.y / d.e).to_numpy(), rcond=None)[0]
    d["use"] = np.abs(d.y - h @ b) < 4 * d.e
    fit = lpc_measure(d, "standard")
    return dict(truth=truth.tolist(), offset=fit["offset"], se=fit["se"], lost=len(d) - fit["n"])


def lpc_orbits():
    z = json.loads((P / "triple.json").read_bytes())
    models = pd.DataFrame(z["rows"], columns=z["fields"])
    # Include two different masses giving the same travel time.
    pick = models.query(
        "clock_s==5 and grid==3500 and mult==1 and mass in [0.5,1.,1.35] and step==1 and selection=='joint'"
    )
    other = models.query(
        "clock_s==5 and grid==3500 and mult==1 and mass==1. and step==0 and selection=='centers'"
    )
    return pd.concat([pick, other]).sort_values(["step", "mass"])


def lpc_wobble(q, model, parallax, which=0):
    # A circular orbit's measured light-time coefficients fix the line of sight.
    # Rotate its two sky projections by all possible node angles.
    from astropy.constants import au, c

    d = q[q.use]
    phi = (d.time.to_numpy() - E) * (2 * np.pi / (model.yr * 31557600)) + np.arctan2(
        model.sin_s, model.cos_s
    )
    scale = parallax * c.value / au.value * np.hypot(model.cos_s, model.sin_s) / model.sin_i
    a = scale * np.sin(phi)
    b = scale * np.sqrt(max(0.0, 1 - model.sin_i**2)) * np.cos(phi)
    s0, c0 = d.s.to_numpy(), d.c.to_numpy()
    B = np.column_stack([a * s0, a * c0, b * c0, -b * s0])
    h = np.vstack([lpc_base(d) / d.e.to_numpy()[:, None], np.r_[np.zeros(5), 1 / 0.085]])
    data = np.column_stack([d.y.to_numpy(), B]) / d.e.to_numpy()[:, None]
    data = np.vstack([data, np.zeros(5)])
    residual = data - h @ np.linalg.lstsq(h, data, rcond=None)[0]
    v, M = residual[:, 0], residual[:, 1:]
    angles = np.arange(180) * np.pi / 90
    node = np.column_stack([np.cos(angles), np.sin(angles)])
    U = np.vstack([np.column_stack([node, sign * node]) for sign in [-1, 1]])
    power = np.sum((U @ (M.T @ M)) * U, axis=1)
    chi = power - 2 * U @ (M.T @ v)
    planted = chi - 2 * U @ (M.T @ M @ U[which])
    return dict(
        au_mass_step=[model.au, model.mass, int(model.step)],
        semimajor_mas=scale,
        snr=np.sqrt(np.clip([power.min(), power.max()], 0, None)).tolist(),
        delta=[chi.min(), np.median(chi), chi.max()],
        injected=planted.min(),
    )


def lpc_single(f, src, which):
    d = lpc_frames(f, src)
    fit = lpc_catalog(f, src, d)
    modes = ["standard", "all", "clean", "levels", "slopes", "color"]
    checks = {k: lpc_measure(d, k) for k in modes}
    inj = lpc_inject(d, 2 * np.pi * (which % 32) / 32)
    return dict(
        id=str(src.name),
        catalog=fit,
        measure=checks,
        injection=inj,
        wobble=[lpc_wobble(d, m, 1.2807, which * 137 % 360) for m in lpc_orbits().itertuples()],
    )


def lpc_results(sets, panel):
    from archive import SID

    # Give controls a deterministic phase and node ordering by ascending ID.
    refs = [lpc_single(sets[j], panel.loc[j], i) for i, j in enumerate(sorted(set(sets) - {SID}))]
    f = sets[SID]
    d = lpc_frames(f, panel.loc[SID])
    obj = lpc_single(f, panel.loc[SID], 0)
    cg = [r["catalog"] for r in refs + [obj]]
    assert all(r["n"] == r["catalog"] for r in cg)
    residual = np.max(np.abs([r["delta"] for r in cg]), axis=0)
    assert max(residual[:3]) < 0.002
    t = target().sort_values("transit_id")
    tt = pd.DataFrame(series(t)[0] * DAY, index=t.transit_id, columns=range(1, 10)).stack()
    idx = pd.MultiIndex.from_arrays([f.transit_id.to_numpy()[d.visit], d.af])
    dt = tt.reindex(idx).to_numpy() - d.time
    assert dt.abs().max() < 0.01
    for key, fit in obj["measure"].items():
        null = np.array([q["measure"][key]["offset"] for q in refs])
        # One control has essentially zero projected loss. Preserve the failed
        # raw comparison. Standardize by each experiment's formal leverage.
        err = np.array([q["measure"][key]["formal"] for q in refs])
        covered = np.array([q["measure"][key]["deep_visits"] >= 2 for q in refs])
        fit["all_raw"] = null.std(axis=0, ddof=1).tolist()
        fit["equivalent"] = ((null / err).std(axis=0, ddof=1) * fit["formal"]).tolist()
        fit["covered"] = int(covered.sum())
        fit["field"] = null[covered].std(axis=0, ddof=1).tolist()
        fit["adopted"] = np.max([fit["se"], fit["field"], fit["equivalent"]], axis=0).tolist()
        fit["larger"] = int((np.linalg.norm(null, axis=1) >= np.linalg.norm(fit["offset"])).sum())
    # Compare 20 mas injections with the radial offset of this target.
    injected = np.array([q["injection"]["offset"] for q in refs])
    true = np.array([q["injection"]["truth"] for q in refs])
    test = np.linalg.norm(obj["measure"]["standard"]["offset"])
    for i, m in enumerate(lpc_orbits().itertuples()):
        contrast = obj["wobble"][i]
        contrast["better_unmodified"] = int(
            sum(r["wobble"][i]["delta"][0] <= contrast["delta"][0] for r in refs)
        )
        contrast["worse_injected"] = int(
            sum(r["wobble"][i]["injected"] >= contrast["delta"][0] for r in refs)
        )
        contrast["parallax_tests"] = [lpc_wobble(d, m, x)["delta"] for x in [1.02, 1.54]]
        del contrast["injected"]
    del obj["injection"]
    return dict(
        target=obj,
        controls=refs,
        max_catalog_error=residual.tolist(),
        time_n=int(dt.count()),
        max_time_error_s=dt.abs().max(),
        inj_larger=int((np.linalg.norm(injected, axis=1) > test).sum()),
        rms_inj=np.sqrt(np.mean((injected - true) ** 2, axis=0)).tolist(),
        recovery_within_10mas=int((np.linalg.norm(injected - true, axis=1) < 10).sum()),
        median_error_mas=np.median(np.linalg.norm(injected - true, axis=1)),
    )


def check_lpc():
    from archive import lpc_data

    output = lpc_results(*lpc_data())
    print(len(output["controls"]), output["max_catalog_error"])
    (P / "astrometry.json").write_text(json.dumps(output, allow_nan=False))


def observer_update(frozen, fit, triple, solutions):
    """Retrospective forecasts, always relative to the original table's cycle."""
    from scipy.stats import norm

    from rivals import ctio_clock

    z = pd.read_csv(P / "centres.csv").sort_values("t")
    k = np.array([row["k"] for row in frozen])
    ref = (np.array([row["bjd_tdb"] for row in frozen]) - 2459000.5) * DAY
    cycles = np.r_[fit["k"], z.k.values]
    y = np.r_[fit["oc"], z.oc.values]

    def design(j):
        return np.vander(j / 1e5, 3, increasing=True)

    def predict(slack):
        err = fit["absolute_clock"][str(float(slack))]["error"]
        w = 1 / np.r_[err, np.hypot(1.0, 0.5 * (z.hi - z.lo).values)]
        X = design(cycles) * w[:, None]
        coef = np.linalg.lstsq(X, y * w, rcond=None)[0]
        scale = max(1.0, np.sum((y * w - X @ coef) ** 2) / (len(y) - 3))
        cov = np.linalg.inv(X.T @ X) * scale
        future = design(k)
        joint = E + k * PER + future @ coef
        sig = np.sqrt(np.sum((future @ cov) * future, axis=1))
        return joint, sig, w, coef, cov, scale

    joint, sig, w, coef, cov, scale = predict(5)
    optimistic = predict(1)[1]
    cautious = predict(15)[1]
    utc = ctio_clock()[1](joint).isot

    # A particular counterexample, with one fewer intervening dip.
    rows = pd.DataFrame(triple["rows"], columns=triple["fields"])
    b = rows.query(
        "grid==3500 and clock_s==5 and step==1 and mult==1 and selection=='joint' and mass==1"
    ).iloc[0]
    star = next(
        s
        for s in solutions
        if s["mult"] == 1
        and s["av"] == 0.25
        and s["skymapper"]
        and not s["drift"]
        and s["atmospheres"] == ["DA", "DA"]
    )
    phase = {"years": np.array([b.yr]), "coef": np.array([[b.cos_s, b.sin_s]])}
    t = cycles.copy()
    t[0] += 1
    y[0] -= PER

    def arrival(j):
        delta = outer_series(phase, t * PER, y, w, star["dp"], j)[0]
        return E + j * PER + 0.5 * DP * PER * j**2 + delta

    # Compare actual neighboring minima, not unwrapped multi-cycle delays.
    near = k - np.rint((arrival(k) - ref) / PER).astype(int)
    offset = arrival(near) - ref
    assert np.all(abs(offset) < PER / 2)
    c95 = norm.ppf(0.975)
    events = [
        dict(
            k=int(k[i]),
            frozen_95_half_s=round(c95 * row["frozen_sigma_s"], 3),
            joint_bjd_tdb=round(2459000.5 + joint[i] / DAY, 9),
            joint_ctio_utc=utc[i],
            joint_offset_s=round(joint[i] - ref[i], 3),
            joint_sigma_s=round(sig[i], 3),
            joint_sigma_clock1_s=round(optimistic[i], 3),
            joint_sigma_clock15_s=round(cautious[i], 3),
            joint_95_half_s=round(c95 * sig[i], 3),
            triple_k=int(near[i]),
            triple_offset_s=round(offset[i], 3),
        )
        for i, row in enumerate(frozen)
    ]
    return dict(
        correction_s=coef.tolist(),
        covariance_s2=cov.tolist(),
        variance_scale=scale,
        triple_years=b.yr,
        events=events,
    )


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
            "localization",
            "triple",
            "astrometry",
        )
    }
    q = pd.read_csv(P / "periods.csv")
    timing = pd.read_csv(P / "centres.csv")
    out["observer_update"] = observer_update(
        out["timetable"], out["rats"]["checks"]["fit"], out["triple"], out["light"]["solutions"]
    )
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

    if "positions" in sys.argv:
        check_lpc()
    elif "triple" in sys.argv:
        print(outer_grid().shape)
    elif "locate" in sys.argv:
        locate_wfi("target" in sys.argv)
    elif "wfi" in sys.argv:
        wfi_summary()
    elif "summary" in sys.argv:
        summary()
    else:
        evaluate()
