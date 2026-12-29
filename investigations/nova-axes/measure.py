"""Statistics from compressed measurements. No archive access."""

import json

import numpy as np
from aras import paired
from lines import blind, groups, rvfit, rvtrial
from motion import (
    RAD,
    T0,
    TAU,
    field,
    plate,
    select,
    solve,
    spatial,
)
from scipy.optimize import brentq
from tracers import trough
from uves import bynight, compare, nightly

P, TC = T0["RS"]


def cycle(t):
    return ((t - TC) / P) % 1


def coeff(a):
    t, v = a.T
    return rvfit(t, v, np.ones(len(t)), P, TC)


def season(t):
    return np.floor((t - 55927.0) / 365.25).astype(int)


def rvstats(a):
    t, v = a.T
    s = np.ones(len(t))
    p, tc = T0["RS"]
    h = (t - tc) * 2 * np.pi / p
    g = season(t)
    g -= g.min()
    r = rvfit(t, v, s, p, tc)
    X = np.c_[np.cos(h), np.sin(h), s]
    fits = []
    for z in [np.stack([np.cos(h * 2), np.sin(h * 2)], axis=1), np.eye(g.max() + 1)[g]]:
        A = np.c_[X, z]
        b = np.linalg.lstsq(A, v, rcond=None)[0]
        fits.append([np.hypot(*b[:2]), np.arctan2(-b[0], b[1]) / TAU, np.sum((A @ b - v) ** 2)])
    alt = []
    for k, d in [(17.5, 0), (19.5, 0), (22.3, -0.010)]:
        alt.append(np.std(v - k * np.sin(h - TAU * d)))
    jack = []
    for j in np.unique(g):
        m = g != j
        jack.append(rvfit(t[m], v[m], s[m], p, tc))
    return r, np.array(fits), np.array(alt), np.array(jack)


def report(a):
    t, y = a.T
    sin = np.sin(TAU * cycle(t))
    s = np.ones_like(t)
    b = coeff(a)
    n = np.arange(len(a))
    g = season(t)

    def stats(m):
        return np.r_[coeff(a[m])[:2], np.polyfit(sin[m], y[m], 1)[0]]

    def delete(z):
        u = np.array([stats(z != j) for j in np.unique(z)])
        # The phase is circular, notably for the emission-line counter-motion.
        u[:, 1] = ((u[:, 1] - b[1] + 0.5) % 1) - 0.5
        return u.std(0) * np.sqrt(len(u) - 1)

    return np.r_[len(t), b[[0, 1, 2, 4]], stats(n >= 0)[2], delete(n), delete(g), blind(t, y, s)[0]]


def heterogeneity(samples):
    # Separate intercepts. Season sign flips under the common-sine null.
    # Diagnostic only, including all five series. Use within-series residual scales.
    rng = np.random.default_rng(817)
    stats = []
    for a in samples:
        t, v = a.T
        s = np.sin(TAU * cycle(t))
        x = s - s.mean()
        y = v - v.mean()
        k = x @ y / (x @ x)
        r = y - k * x
        w = (len(x) - 2) / (r @ r)
        stats.append((x, y, k, w * (x @ x), season(t)))
    weights = np.array([b[3] for b in stats])

    def scatter(k):
        avg = np.average(k, axis=-1, weights=weights)
        return avg, ((k - avg[..., None]) ** 2 * weights).sum(-1)

    k0, z = scatter(np.array([b[2] for b in stats]))
    trials = []
    for x, y, k, w, g in stats:
        r = y - k0 * x
        score = np.array([x[g == j] @ r[g == j] for j in np.unique(g)]) / (x @ x)
        trials.append(k0 + rng.choice([-1.0, 1.0], size=(8192, len(score))) @ score)
    return k0, z, int(np.sum(scatter(np.column_stack(trials))[1] >= z))


def masses(k, i=68.81, mg=0.8):
    f = 1.036149e-7 * P * k**3
    m = brentq(lambda a: a**3 * np.sin(i * RAD) ** 3 / (a + mg) ** 2 - f, 0.01, 10.0)
    return np.array([f, m])


def skyerr(x, phase):
    # Linearized covariance retaining the correlations with parallax.
    z = solve(x, phase)[0]

    def model(a, i, n):
        c, s = np.cos(n * RAD), np.sin(n * RAD)
        return spatial(x, phase) @ (a * np.r_[c, s, np.cos(i * RAD) * np.array([-s, c])])

    w = z[2:]
    M = (
        np.column_stack(
            [plate(x), *[(model(*v) - model(*w)) / 0.00001 for v in w + 0.00001 * np.eye(3)]]
        )
        / x[:, 4, None]
    )
    cov = np.linalg.inv(M.T @ M)[4:, 4:]
    group = np.floor((x[:, 0] - 56800) / 182.625)
    jk = np.array([solve(x[group != j], phase)[0][1:] for j in np.unique(group)])
    jc = np.cov(jk.T, bias=True) * (len(jk) - 1)
    # Propagate one hundredth of a cycle in the external conjunction time.
    shift = (solve(x, phase + 0.01)[0][1:] - solve(x, phase - 0.01)[0][1:]) / 2
    # Use each covariance separately and report the wider interval.
    rng = np.random.default_rng(27418)
    out = []
    for m in [cov, jc]:
        draw = rng.multivariate_normal(z[1:], m + np.outer(shift, shift), size=50000)
        for sig in [0.1, 0.25]:
            for offset in [0, 0.025, 0.05]:
                ds = 1 / (draw[:, 0] + offset)
                u = rng.normal(1, sig, size=(2, len(ds)))
                i = np.rad2deg(np.arctan2(6100 * ds * u[0] / 2.68, 4450 * u[1]))
                out.append(
                    np.percentile(np.minimum(draw[:, 2], 180 - draw[:, 2]) - i, [2.5, 50, 97.5])
                )
    return z, np.sqrt(np.diag(cov)), np.sqrt(np.diag(jc)), shift, np.array(out)


def target(a):
    meta = json.loads(a["metadata"].item())
    ledger = meta["uv"]
    log = meta["aras"]
    uv = nightly(ledger, a["uv"])
    z = a["RS"]
    ga = groups(z[:, 0], z[:, 1:])
    sub = [r for r in ledger if not r[4]]
    red = nightly(ledger, a["uv"], setup=0)

    def night(v):
        return bynight(sub, v)[:, 1]

    core = np.column_stack([night(col) for col in trough(a["cores"]).T])
    obs = np.array([r[3] for r in log])
    t = np.array([r[2] for r in log])
    return ledger, uv, ga, red, core, t, obs


def banddata(a, ledger):
    sub = [r for r in ledger if not r[4]]

    def array(v):
        return np.array([[bynight(sub, t) for t in b] for b in v])

    return array(a["bands"][..., 0]), array(a["bands"][..., 2]), array(a["mag"][..., 0])


def matched(red, core):
    mg = core[:, 2]
    ca = core[:, 4]
    return np.c_[red[:, 1], mg, ca, red[:, 1] - mg, ca - mg]


def astro(a):
    x = select(a["scanRS"])
    phase = coeff(target(a)[1])[1]
    return x, phase, skyerr(x, phase)


def trials(a):
    ledger, uv, ga, red, core, t, o = target(a)
    samples = [a["DK94"], a["FJHS00"], a["CASLEO"], uv, ga[:, :2]]
    print(
        "historical and modern N K phase zero RMS sine / night & season JK(K,phase,sine) / period"
    )
    for d in samples:
        print(report(d).round(4))
    print("heterogeneity", heterogeneity(samples))
    for d in (uv, ga[:, :2]):
        print("alternatives, omissions", *[q.round(3) for q in rvstats(d)[1:]])
        print("trials", rvtrial(*d.T, np.ones(len(d)), P, TC)[:3])
    print("wings", report(compare(ledger, a["alpha"])).round(3))
    bands, inj, mg = banddata(a, ledger)
    print(
        "external K, calibrated K, mask K",
        *[np.round([[coeff(t)[0] for t in q] for q in v], 3) for v in [bands, inj, mg[:2]]],
    )
    for i in [0, 3]:
        alt = np.column_stack((red[:, 0], red[:, 1] - bands[i, 0, :, 1]))
        print("paired red minus narrow", report(alt).round(3))
    print(
        "Mg, Ca, etc. sine K and errors",
        np.round([report(np.c_[red[:, 0], v])[[5, 8, 11]] for v in core.T], 3),
    )
    for k in ["UVES", "blur", "ARAS", "header", "injectA", "injectB"]:
        if k == "UVES":
            d = matched(red, core)
        elif k == "blur":
            d = np.column_stack([bynight([r for r in ledger if not r[4]], v)[:, 1] for v in a[k].T])
        else:
            d = a[k]
        y, b = (red[:, 0], np.repeat("VLT", len(red))) if k in ["UVES", "blur"] else (t, o)
        q, e, u, n = paired(y, b, d)
        print(k, q.round(3), e.round(3), n, "omit", u[:, 3].round(3) if len(u) else "")
        if k in ["ARAS", "header"]:
            for g in [season(y), np.floor(y / 30)]:
                J = np.array(
                    [paired(y[g != j], b[g != j], d[g != j], 2)[0][3] for j in np.unique(g)]
                )
                print("block", len(J), J.min(), J.max(), J.std() * np.sqrt(len(J) - 1))
        if k == "ARAS":
            for j in np.unique(o):
                m = o == j
                if sum(m) > 2:
                    print(j, paired(y[m], b[m], d[m], 2)[0].round(3))
    x, phase, r = astro(a)
    print("sky", *[np.round(q, 3) for q in r])
    print(
        "controls",
        np.round(field([a["field" + str(j)] for j in range(24)])[:, [4, 5, 9, 15, 16]].max(0), 3),
    )
    print(
        "mass",
        [masses(k).round(3) for k in [13.49, 17.5, 19.5, 20.16, 22.22]],
        masses(19, 80, 0.6),
        masses(21.3, 60, 1.0),
    )


def stress(t, o, y):
    from itertools import product

    x = np.sin(TAU * cycle(t))

    def partial(z):
        a = z.copy()
        for j in np.unique(o):
            a[o == j] -= a[o == j].mean()
        return a

    xx = partial(x)
    yy = partial(y)
    k = xx @ yy / (xx @ xx)
    full = np.c_[x, *[o == i for i in np.unique(o)]]

    def slope(m):
        return np.linalg.lstsq(full[m], y[m], rcond=None)[0][0]

    out = []
    for g in [np.floor(t), np.floor(t / 30), season(t)]:
        v = np.array([slope(g != i) for i in np.unique(g)])
        out.append([v.min(), v.max(), v.std() * np.sqrt(len(v) - 1)])
    g = season(t)
    weights = np.array([np.sum(xx[g == i] * yy[g == i]) for i in np.unique(g)])
    signs = np.array(list(product([-1, 1], repeat=len(weights))))
    tail = np.sum(signs @ weights >= xx @ yy - 1.0e-7)
    return np.r_[k, np.array(out).ravel(), tail, len(signs)]


def line_check(a):
    """Fixed countermodels. Every prediction gets an independently fitted constant."""
    ledger, uv, ga, red, core, t, o = target(a)
    subset = [r for r in ledger if not r[4]]
    earth = bynight(subset, np.array([r[3] for r in subset]))[:, 1]
    mg = core[:, 2]
    x = np.sin(TAU * cycle(red[:, 0]))
    nulls = np.array([np.std(mg), np.std(mg - earth), np.std(mg - 20 * x)])
    pred = np.linalg.lstsq(np.c_[x, earth, np.ones_like(x)], mg, rcond=None)[0]
    u = stress(t, o, a["ARAS"][:, 3])
    floor = max(abs(stress(t, o, a[k][:, 3])[0]) for k in ["injectA", "injectB"])
    total = np.linalg.norm([max(u[3:10:3]), floor, u[0] - stress(t, o, a["header"][:, 3])[0]])
    return nulls, pred, total


def transfer(a):
    """Retrospective prediction of all seven trough shapes across instruments."""
    from scipy.ndimage import gaussian_filter1d
    from tracers import CVEL, VV, shape_coordinates

    ledger, _, _, red, _, t, obs = target(a)
    subset = [r for r in ledger if not r[4]]
    when = red[:, 0]
    # One template contribution per UVES night, even on multiple-exposure nights.
    dates = np.array([r[2] for r in subset]) // 1
    np.testing.assert_array_equal(np.unique(dates), when // 1)
    y = np.array([np.median(a["cores"][dates == j], axis=0) for j in np.unique(dates)])
    res = np.array([r[5] for r in json.loads(a["metadata"].item())["aras"]])
    blur = np.sqrt((CVEL/res)**2 - 7**2) / (2.355 * 2)  # 2 km/s samples
    grid = abs(VV + 40) <= 45
    u = VV[grid]
    sin = np.sin(TAU*cycle(when))
    cache = {width: gaussian_filter1d(y, width, axis=-1) for width in np.unique(blur)}

    def prediction(epoch, profiles, train):
        diff = sin - np.sin(TAU * cycle(epoch))
        models = []
        for k in [0, 20]:
            shifted = np.array([[np.interp(u + k*dv, VV, line) for line in night]
                                for night, dv in zip(profiles[train], diff[train])])
            z = np.median(shape_coordinates(shifted), axis=0)
            models.append(z / np.linalg.norm(z, axis=-1, keepdims=True))
        return np.stack(models, axis=1)  # line, hypothesis, coefficient

    internal = np.array([prediction(date, y, season(when) != season(date)) for date in when])
    external = np.array([prediction(date, cache[g], np.ones(len(y), bool))
                         for date, g in zip(t, blur)])
    # 1 - cosine of smooth profiles. Counts of pixels are never trial counts.
    def loss(model, features):
        return 1 - np.sum(model * features[:, :, None, :], axis=-1)

    scores = [loss(internal, shape_coordinates(y[:, :, grid]))]
    scores.extend(loss(external, f) for f in a["shape_aras"])
    print("Shape loss, stationary and moving, per wavelength in REST order")
    for label, score in zip(["UVES seasons", "ARAS terrestrial", "ARAS header"], scores):
        print(label, score.mean(0).round(4))
    for grouping in [season(t), obs]:
        for g in np.unique(grouping):
            ok = grouping != g
            d = scores[1][ok].mean(0)
            print("ARAS shape loss without", g, d[:, 0].round(3), d[:, 1].round(3))
            assert d[2, 0] < d[2, 1] and d[4, 0] > d[4, 1]
    return np.array([z.mean(0) for z in scores])
