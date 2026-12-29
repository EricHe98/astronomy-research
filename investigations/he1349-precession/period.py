"""Timing and profile alternatives. Inputs are night groups, not pixels."""

import numpy as np
import pandas as pd
from forecast import (
    PERIODS,
    collapse,
    kernel,
    mixture,
    published,
    score,
    season,
)
from scipy.signal import find_peaks


def nights(rows, key="median_v", cut=None):
    good = [r for r in rows if r["passed"] and r["group"] in ("bridge", "new", "reserve")]
    a = pd.DataFrame(good)
    if key in ("line1", "line2", "line3"):
        a["value"] = [x[int(key[-1]) - 1] for x in a.half]
    elif key in ("700", "1000", "linear", "cubic", "strict"):
        a["value"] = [x[key][0] if x[key] is not None else np.nan for x in a.alt]
    else:
        a["value"] = a[key]
    if cut:
        a = a[a.group.isin(cut)]
    return collapse(a[np.isfinite(a.value)])


def series(old, fresh):
    return pd.concat([old, fresh], ignore_index=True).sort_values("mjd").reset_index(drop=True)


def past(d):
    out = {}
    for name, s, w, c, old in [
        ("base", 3.0, 35.0, 30.0, published()),
        ("omit11", 3.0, 35.0, 30.0, published().iloc[1:]),
        ("wide", 8.0, 35.0, 30.0, published()),
        ("extra", 3.0, 70.0, 60.0, published()),
    ]:
        v = {}
        for p in PERIODS:
            m = mixture(old, p, d.mjd.values, s, w, c)
            v[str(p)] = {"all": score(m, d, white=w, common=c)}
            years = season(d.mjd)
            if len(set(years)) > 1:
                for yr in sorted(set(years)):
                    v[str(p)][str(yr)] = score(m, d, years != yr, w, c)
        out[name] = v
    return out


def drift(d, times, law="period", future_sigma=None):
    """Retrospective smooth clocks. All share P and dP/dt at MJD 58000."""
    from scipy.optimize import least_squares

    def design(t, q):
        p, slope = q
        u = (t - 58000) / p
        # Integrate cycles for linear P, linear log(P) or linear frequency.
        if law == "period":
            cycles = np.log1p(u*slope)/slope if abs(slope)>1.e-10 else u
        elif law == "log_period":
            cycles = -np.expm1(-u*slope)/slope if abs(slope)>1.e-10 else u
        elif law == "frequency":
            cycles = u - 0.5*slope*u**2
        else:
            raise ValueError(law)
        a = 2*np.pi*cycles
        return np.column_stack([np.ones_like(t), np.cos(a), np.sin(a)])

    t = d.mjd.to_numpy()
    L = np.linalg.cholesky(kernel(t, d.sigma))
    y = np.linalg.solve(L, d.value)

    def solve(q):
        x = np.linalg.solve(L, design(t,q))
        b = np.linalg.lstsq(x, y, rcond=None)[0]
        return y-x@b, b

    fits = [least_squares(lambda q: solve(q)[0], [p,s], bounds=([280,-.065],[720,.065]),
                          xtol=1e-12,ftol=1e-12, x_scale=[400,.03])
            for p in range(300,711,40) for s in [-.05,-.025,0.,.025,.05]]
    opt = min((f for f in fits if f.success), key=lambda f:f.cost)
    b = solve(opt.x)[1]
    prediction = design(times, opt.x) @ b
    out = dict(p=opt.x.tolist(), chi=2*opt.cost, prediction=prediction.tolist())
    if future_sigma is None:
        return out
    # A new season. Propagate the five fitted coefficients in this local mode.
    # Do not shrink any noise term when the residuals happen to be small.
    assert not set(season(t)).intersection(season(times))

    def jacobian(dates):
        def direction(h):
            return (design(dates, opt.x+h)-design(dates, opt.x-h)) @ b / (2*np.linalg.norm(h))
        return np.column_stack([design(dates, opt.x), direction([.001,0]), direction([0,1e-7])])

    W = np.linalg.solve(L, jacobian(t))
    J = jacobian(times)
    cov = J @ np.linalg.solve(W.T @ W, J.T) + kernel(times, future_sigma)
    out["sigma"] = np.sqrt(np.diag(cov)).tolist()
    out["correlation"] = (cov/np.outer(out["sigma"], out["sigma"])).tolist()
    return out


def predictive_test(model, velocities, extraction_sigma=None):
    """Joint chi-square and twice negative log density, no common constant."""
    sigma = np.asarray(model["sigma"])
    cov = np.outer(sigma, sigma) * model["correlation"]
    # New season only. Keep 95 km/s even if formal extraction errors are smaller.
    if extraction_sigma is not None:
        err = np.asarray(extraction_sigma)
        assert err.shape == sigma.shape and np.all(err > 0)
        cov += np.diag(np.maximum(err**2 - 95**2, 0))
    values = np.asarray(velocities)
    assert values.shape == sigma.shape and np.isfinite(values).all()
    diff = values - model["prediction"]
    chi = float(diff @ np.linalg.solve(cov, diff))
    return chi, chi + np.linalg.slogdet(cov)[1]


def shape_rivals(a):
    """Same training data and bounds. Only the smooth evolution law varies."""
    reserve = a[a.group == "reserve"]
    earlier = a[a.group != "reserve"]
    dates = np.array([61116., 61138., 61153., 61200., 61234.])
    out = dict(mjd=dates.tolist())
    for law in ("period", "log_period", "frequency"):
        old = drift(earlier, reserve.mjd.to_numpy(), law, reserve.sigma.to_numpy())
        new = drift(a, dates, law, np.full(len(dates), 95.0))
        out[law] = dict(through_2024=old, through_2025=new,
                        test_2025=predictive_test(old, reserve.value.to_numpy()))
    return out


def retrospective(d, enlarged):
    complete = series(published(), d)
    out = {}
    modern = complete.group.isin(["new","reserve"])
    dates = complete.mjd[complete.group=="reserve"].to_numpy()
    for name, floor in [("original",0),("symmetric",95.)]:
        a = complete.copy()
        if floor:
            a.loc[modern,"sigma"] = np.maximum(floor, enlarged)
        pre = a[a.group == "new"]
        costs = {}
        for p in PERIODS:
            m = summarize(mixture(published(),p,pre.mjd.to_numpy()))
            r = pre.value.to_numpy() - m["mean"]
            costs[str(p)] = float(r @ np.linalg.solve(m["cov"]+kernel(pre.mjd,pre.sigma),r))
        out[name] = dict(train=drift(a[a.group!="reserve"], dates), all=drift(a, dates),
                         earlier=costs, sigma=a.sigma.tolist())
        if floor:
            out[name]["rivals"] = shape_rivals(a)
    return out


def profile(d, periods, h=1, white=35.0, common=30.0, split=False):
    # Batch GLS. Optionally refit the whole shape, including phase, in
    # each era at the SAME period. Reject changes of shape only if forced.
    t = d.mjd.to_numpy()
    y = d.value.to_numpy()
    W = np.linalg.inv(kernel(t, d.sigma, white, common))
    chi = []
    coef = []
    cov = []
    for ps in np.array_split(periods, 1 + len(periods) // 800):
        a = 2 * np.pi * (t[None, :] - 58000) / ps[:, None]
        X = np.stack(
            [np.ones_like(a)] + [f(j * a) for j in range(1, h + 1) for f in (np.cos, np.sin)],
            axis=-1,
        )
        if split:
            g = t >= 59580
            X = np.concatenate([X * (~g)[None, :, None], X * g[None, :, None]], axis=-1)
        Q = X.transpose(0, 2, 1) @ W
        E = np.linalg.inv(Q @ X)
        b = (E @ Q) @ y
        r = y - (X @ b[:, :, None])[:, :, 0]
        chi.extend(np.sum((r @ W) * r, axis=1))
        coef.extend(b)
        cov.extend(E)
    return np.array(chi), np.array(coef), np.array(cov)


def scan(d, h=1, white=35.0, common=30.0, split=False):
    ps = np.arange(200.0, 1000.01, 0.1)
    z, b, e = profile(d, ps, h, white, common, split)
    ix = find_peaks(-z)[0]
    ix = np.union1d(ix, [np.argmin(z)])
    minima = ix[np.argsort(z[ix])][:6]
    i = minima[0]
    inside = z <= z[i] + 1
    left = np.flatnonzero(~inside & (ps < ps[i]))
    right = np.flatnonzero(~inside & (ps > ps[i]))
    return dict(
        n=len(d),
        p=ps[i],
        lo=ps[1 + left[-1]] if len(left) else ps[0],
        hi=ps[right[0] - 1] if len(right) else ps[-1],
        chi=z[i],
        dof=len(d) - b.shape[1] - 1,
        coeff=b[i],
        modes=np.stack([ps[minima], z[minima]], axis=1),
        fixed={
            str(x): q
            for x, q in zip(
                [365.25] + PERIODS,
                profile(d, np.array([365.25] + PERIODS), h, white, common, split)[0],
            )
        },
    )


def forecast(d, t, annual=False):
    # Profile likelihood weights per unit frequency. Include all local
    # maxima rather than guessing which frequency count is correct.
    p = np.array([365.25]) if annual else 1 / np.linspace(1 / 1000, 1 / 200, 8001)
    chi, b, cov = profile(d, p)
    w = np.exp(-0.5 * (chi - chi.min()))
    w /= w.sum()
    use = w > w.max() * 1.0e-10
    w = w[use]
    w = w / w.sum()
    a = 2 * np.pi * (t[None, :] - 58000) / p[use, None]
    X = np.stack([np.ones_like(a), np.cos(a), np.sin(a)], axis=-1)
    return w, (X @ b[use, :, None])[:, :, 0], X @ cov[use] @ X.transpose(0, 2, 1)


def summarize(mix):
    prob, mu, cov = mix
    m = prob @ mu
    V = np.tensordot(prob, cov, axes=1) + ((mu - m).T * prob) @ (mu - m)
    return dict(mean=m, cov=V, scale=np.sqrt(np.diag(V)))


def predictions(data, t):
    bridge = data[data.group == "bridge"]
    new = data[data.group == "new"]
    old = published()
    joint = series(old, data)
    tests = {
        "modern": forecast(new, t),
        "annual": forecast(new, t, annual=True),
        "one_clock": forecast(joint, t),
        "old_plus_bridge": forecast(series(old, bridge), t),
    }
    for p in PERIODS:
        tests[str(p)] = mixture(old, p, t)
    return tests


def reserve_lock(data, t):
    ext = data[data.group == "new"]
    a = series(published(), data)
    return dict(
        mjd=t,
        tests={k: summarize(v) for k, v in predictions(data, t).items()},
        historical=past(ext),
        bridge=past(data[data.group == "bridge"]),
        early=scan(published()),
        early_bridge=scan(series(published(), data[data.group == "bridge"])),
        extension=scan(ext),
        joint=scan(a),
        second=scan(a, h=2),
        separate_shapes=scan(a, split=True),
    )
