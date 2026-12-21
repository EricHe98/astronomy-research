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
    out = dict(forecasts=result, weights=models, outer=a, field=field)
    (P / "diagnostics.json").write_text(json.dumps(out, indent=2))


def summary():
    # Each section records a different test. The model weights are conditional
    # sensitivity analyses and must not be multiplied together.
    out = {
        name: json.loads((P / (name + ".json")).read_text())
        for name in ("diagnostics", "physical", "repeat")
    }
    q = pd.read_csv(P / "periods.csv")
    timing = pd.read_csv(P / "centres.csv")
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
        count=len(n), best=n.gain.max(), observed=float(pd.read_csv(P / "cycles.csv").gain.max())
    )
    (HERE / "evidence.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n"
    )


if __name__ == "__main__":
    import sys

    if "summary" in sys.argv:
        summary()
    else:
        evaluate()
