"""Offline measurement of velocity correlations and empirical power."""

import gzip
import json
from datetime import datetime, timezone
from itertools import product
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

V = np.arange(-250.0, 251.0, 2.0)
IN = abs(V) <= 130


def standardized(cc):
    z = cc - cc.mean(1, keepdims=True)
    scale = z[:, abs(V) > 118].std(1)
    return z / np.maximum(scale, 0.5 * np.median(scale))[:, None]


def loc(x, lo=-100, hi=120):
    use = (V >= lo) & (V <= hi)
    return V[use][x[use].argmax()]


def fmodel(p):
    y = np.full(V.shape, p[0])
    for h, m, w in np.reshape(p[1:], (-1, 3)):
        y += h * np.exp(-0.5 * ((V - m) / w) ** 2)
    return y


def linefit(y, starts):
    guess = [np.median(y[IN])]
    lo = [-np.inf]
    hi = [np.inf]
    for v in starts:
        guess.extend([max(0.2, np.interp(v, V, y)), v, 10.0])
        lo.extend([0.0, v - 18.0, 3.0])
        hi.extend([np.inf, v + 18.0, 45.0])
    fit = least_squares(lambda p: (fmodel(p) - y)[IN], guess, bounds=(lo, hi))
    assert fit.success
    return fit.x


def peaks(y):
    first = loc(y)
    # Peak search without putting in a predicted velocity or separation.
    use = (abs(V) <= 120) & (abs(V - first) >= 35)
    second = V[use][y[use].argmax()]
    return sorted([first, second])


def combine(arr):
    return arr.sum(0) / len(arr) ** 0.5


def errors(z, starts):
    # delete an entire wavelength order / block, paired across exposures
    v = combine(z)
    fit = linefit(v, starts)
    full = fit[2::3]
    draws = np.array([linefit(v - zi / len(z) ** 0.5, full)[2::3] for zi in z])
    if len(starts) == 2:
        draws = np.column_stack([draws, draws[:, 1] - draws[:, 0]])
    return fit, np.std(draws, axis=0) * np.sqrt(len(z) - 1)


def unpack(data):
    # The same wavelength intervals in successive UVES exposures repeat,
    # hence each contributes to a single block of a paired sum.
    uv = standardized(data["uv1"]) + standardized(data["uv2"])
    return {
        "UVES": uv / np.sqrt(2),
        "Mar10": standardized(data["10"][0]),
        "Mar12": standardized(data["12"][0]),
    }


def valley(y):
    # Strongest pair above both the intervening trough and the median baseline.
    # The two peaks must straddle an interior point by at least 20 km/s each.
    u = y[..., abs(V) <= 120]
    base = np.median(y[..., abs(V) > 130], axis=-1, keepdims=True)
    a = np.maximum.accumulate(u, axis=-1)[..., :-20]
    b = np.maximum.accumulate(u[..., ::-1], axis=-1)[..., ::-1][..., 20:]
    return np.max(np.minimum(a, b) - np.maximum(base, u[..., 10:-10]), axis=-1)


def nulls(z, control, sigmas, N=8192):
    rng = np.random.default_rng(15041)
    y = combine(z)
    score = valley(y)
    # Recenter by spectral block. Preserve the cross-velocity covariance,
    # including side lobes and the scatter in strength between lines.
    residual = z - z.mean(0)
    noise = rng.choice([-1.0, 1.0], size=(N, len(z))) @ residual / np.sqrt(len(z) - 1)
    # A different observed stellar profile from Nov 2001. Scale to each
    # night's observed peak and try three amounts of extra broadening.
    ctrl = combine(standardized(control))
    ctrl -= np.median(ctrl)
    strengths = []
    for wid in sigmas:
        template = gaussian_filter1d(ctrl, wid / 2) if wid else ctrl.copy()
        template *= y.max() / template.max()
        single = template + noise
        strengths.append(int((valley(single) >= score).sum()))
    return score, strengths, noise, ctrl


def power(z, control):
    score, counts, noise, ctrl = nulls(z, control, [0, 10, 25])
    y = combine(z)
    fp = []
    for wid in [0, 10, 25]:
        t = gaussian_filter1d(ctrl, wid / 2) if wid else ctrl.copy()
        t *= y.max() / t.max()
        fp.append(valley(noise + t))
    threshold = np.max([np.quantile(f, 0.99) for f in fp])
    rec = []
    for sep in [40, 75, 110]:
        s = np.interp(V + 10, V, gaussian_filter1d(ctrl, 4.0))
        s = np.interp(V - sep / 2, V, s) + np.interp(V + sep / 2, V, s)
        sim = noise + s * (y.max() / np.max(s))
        ok = valley(sim) > threshold
        for sign in [-1, 1]:
            q = (sign * V >= 0) & (sign * V <= 120)
            ok &= abs(V[q][sim[:, q].argmax(1)] - sign * sep / 2) < 12
        rec.append(ok.mean())
    return score, threshold, counts, rec


def details(a):
    out = {}
    for name, z in unpack(a).items():
        y = combine(z)
        fit, err = errors(z, peaks(y))
        mu = fit[2::3]
        assert 2 == len(mu) and mu[1] > mu[0]
        other = (
            [
                standardized(a["uv1"]),
                standardized(a["uv2"]),
                (standardized(a["1alt"]) + standardized(a["2alt"])) / np.sqrt(2),
            ]
            if name == "UVES"
            else [standardized(q) for q in a[name[-2:]][1:]]
        )
        variants = [linefit(combine(x), mu)[2::3] for x in other + list(np.array_split(z, 2))]
        variants.append(peaks(y))
        diff = np.array(variants) - mu
        shape = np.max(np.abs(np.column_stack([diff, diff[:, 1] - diff[:, 0]])), axis=0)
        # Per-component velocity floors include absolute zero. Separation cancels it.
        total = np.hypot(err, np.maximum(shape, [3.0, 3.0, 4.0]))
        out[name] = dict(
            curve=y, fit=fit, err=err, sd=total, choices=np.array(variants), span=mu[1] - mu[0]
        )
    return out


def bright(a):
    air = a["oxygen"]
    delta = -55.48 - np.median(a["standard"]) - air[:, 1]
    b = []
    for yr in [2012, 2014, 2020]:
        z = standardized(a[str(yr)])
        p, se = errors(z, [loc(combine(z))])
        raw = p[2]
        add = delta[air[:, 0] == yr][0]
        b.append([raw, add, raw + add, max(3.0, abs(add), se[0])])
    return np.array(b)


def ancillary(a):
    for k in [f"uv{n}" for n in [0, 3, 4, 6, 8, 11, 12, 14, 16, 18, 20, 22]] + [
        "feros11",
        "feros12",
        "feros13",
        "2012",
        "2013",
        "2014",
        "2020",
    ]:
        y = combine(standardized(a[k]))
        print(
            k,
            "maximum, score, trough/peak",
            V[y.argmax()],
            round(y.max(), 2),
            round(valley(y) / y.max(), 3),
        )
    for label, ok in [("bright", a["gaia"][:, 1] < 15.3), ("all", np.ones(13, bool))]:
        y = combine(standardized(a["rvs"][ok]))
        print("Gaia", label, len(a["rvs"][ok]), V[y.argmax()], round(y.max(), 1))
    g = a["fiber"]
    print(
        "Fibre peak contrast (target maximum, control median)",
        g[:21, 3].max(),
        np.median(g[:21, -1]),
    )
    print("Reserved three, then centered", g[18:, :4])
    print("Keck red / correction / differential / allowance", np.round(bright(a), 2))


A = np.array(
    [
        [2573.0749, 1.70, 0.20],
        [2576.0111, 3.00, 0.30],
        [2624.7388, 3.10, 0.32],
        [2707.5117, 0.80, 0.32],
        [2947.0845, 1.20, 0.47],
        [2948.0948, 1.80, 0.39],
        [3008.7620, 1.40, 0.65],
        [3009.8520, 1.70, 0.47],
        [3014.7600, 5.80, 0.47],
        [3014.8208, 5.40, 0.30],
        [3044.8341, 1.80, 0.20],
        [3045.8282, 1.25, 0.20],
    ]
)


def orbit(t, p=48.3777, tp=2354.18, e=0.5784, w=11.8):
    m = 2 * np.pi * (t - tp) / p
    E = m
    for _ in range(10):
        E = E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return np.cos(nu + np.deg2rad(w)) + e * np.cos(np.deg2rad(w))


def relative_speed(p=48.3777, e=0.5784, m=1.32):
    return (2 * np.pi * 1.3271244e11 * m / (p * 86400)) ** (1 / 3) / (1 - e**2) ** 0.5


def read_stamps():
    rows = json.loads(gzip.decompress(Path("observations.json.gz").read_bytes()))["files"]

    def when(r):
        if "jd" in r:
            return r["jd"] - 2450000
        _, day, sec, _ = r["file"].split(".")
        stamp = datetime.strptime(day, "%Y%m%d").replace(tzinfo=timezone.utc)
        return (stamp.timestamp() + int(sec) + r["exptime"] / 2) / 86400 + 2440587.5 - 2450000

    def dates(test):
        return np.array([when(r) for r in rows if test(r)])

    uv = dates(lambda r: r["group"] == "uv" and r["idx"] in [1, 2])
    nights = [uv] + [
        dates(
            lambda r: (
                r["group"] == "old"
                and r["file"].startswith("HI.200403" + day)
                and r["targname"] == "KH 15D"
                and r["exptime"] > 1000
            )
        )
        for day in ["10", "12"]
    ]
    assert [len(x) for x in nights] == [2, 8, 7]
    later = dates(
        lambda r: (
            r["group"] == "new" and r["targname"].lower() == "kh15d" and "2013" not in r["file"]
        )
    )
    assert len(later) == 3
    return nights, np.sort(later)


def velocities(t, x):
    p, tp, e, w, ma, mb, ga = x
    h = orbit(np.asarray(t), p, tp, e, w)
    # Ordered B, A. Near periastron B approaches. sin i taken as 1.
    return ga + h[..., None] * relative_speed(p, e, ma + mb) * np.array([-ma, mb]) / (ma + mb)


POON = np.array([48.3777, 2354.18, 0.5784, 11.8, 0.60, 0.72, 18.6])
PRINTED = np.array([48.381, 2351.90, 0.574, 13.0, 0.60, 0.72, 18.6])
WINN = PRINTED.copy()
WINN[1] = 2354.44  # Fig. 11-compatible sensitivity, NOT printed as an erratum.


def winn_check():
    # Digitized right panel of arXiv:astro-ph/0602352 p14. At each vertical
    # error bar interpolate the black curve. Axes in the PDF content stream.
    # The first point matches JD 2452242.7649. The 2947.0845 datum is absent.
    points = np.vstack([[2242.7649,9,.32],np.delete(A,4,axis=0)])
    curve = np.array([8.6052,1.2723,3.0304,3.2907,.9779,1.8638,1.4021,
                      1.9955,6.0164,6.0900,1.8820,1.1817])
    score = np.sum(((curve-points[:,1])/points[:,2])**2)
    def residual(p):
        x = WINN.copy()
        x[1] = p[0]
        return velocities(points[:,0],x)[:,1]-curve
    tp = least_squares(residual,[2354.4]).x[0]
    cost = np.sum((velocities(A[:,0],PRINTED)[:,1]-A[:,1])**2/(1+A[:,2]**2))
    print("Table 3 bright-A working cost, plotted chi2, reconstructed Tp",cost,score,tp)
    np.testing.assert_allclose([cost,score,tp],[47.285,12.978,2354.493],atol=0.003,rtol=0)
    assert abs(tp-WINN[1])<0.06


# Silvia & Agol (2008) Table 1. As for Winn and Poon, hold sin i = 1.
SILVIA = np.array([48.359, 2352.72, 0.51, 5.1, 0.60, 0.72, 18.6])
PUBLISHED = [
    ("Poon", POON, [0.0002, 0.02, 0.0009, 0.06]),
    ("Winn", WINN, [0.005, 0.7, 0.017, 2.0]),
    ("Silvia & Agol", SILVIA, [0.0012, 0.13, 0.008, 1.3]),
]


def experiment(data, verbose=True):
    nights, later = read_stamps()
    b = bright(data)
    D = details(data)
    obs = np.array([d["fit"][2::3] for d in D.values()])
    sig = np.array([d["sd"][:2] for d in D.values()])

    def predict(x):
        return np.stack([velocities(t, x).mean(axis=0) for t in nights])

    def costs(x, jitter=1):
        aerr = np.hypot(A[:, 2], jitter)
        first = (velocities(A[:, 0], x)[:, 1] - A[:, 1]) / aerr
        second = (velocities(later, x)[:, 0] - b[:, 2]) / b[:, 3]
        return np.r_[first, second]

    def fit(which=(0, 2), jitter=1, p=48.3777):
        # Do not let the marginal March 10 red shoulder drive the solution.
        def residual(y):
            x = np.r_[p, y]
            vv = ((predict(x) - obs) / np.hypot(sig, 3.0))[list(which)]
            return np.r_[costs(x, jitter), vv.ravel()]

        fit = least_squares(
            residual,
            [2353, 0.58, 10, 0.65, 0.73, 18.6],
            bounds=([2349, 0.35, -45, 0.57, 0.55, 12], [2357, 0.75, 45, 0.76, 0.85, 25]),
            xtol=1e-11,
            ftol=1e-11,
        )
        assert fit.success
        x = np.r_[p, fit.x]
        return x, fit.fun @ fit.fun

    x, loss = fit()
    if verbose:
        print("Midpoints", np.round([t.mean() for t in nights], 4), np.round(later, 5))
        for tag, model in [(name, m) for name, m, _ in PUBLISHED] + [("trial", x)]:
            y = predict(model)
            print(
                tag,
                np.round(model, 4),
                "direct",
                np.round(y, 2).tolist(),
                "split",
                np.round(np.diff(y).ravel(), 2),
                "bright cost",
                round(np.sum(costs(model) ** 2), 2),
            )
            print("bright B", velocities(later, model)[:, 0].round(2))
            print(
                "equivalent total masses",
                np.round(
                    np.array([r["span"] for r in D.values()]) ** 3
                    * (model[4] + model[5])
                    / np.diff(y).ravel() ** 3,
                    2,
                ),
            )
            print("reflected A+B alternatives", np.round(2 * model[-1] - y, 2))
        print("conditional joint cost", loss)
        for which, jitter, p in [
            ((0,), 1, 48.3777),
            ((2,), 1, 48.3777),
            ((0, 1, 2), 1, 48.3777),
            ((0, 2), 0.5, 48.3777),
            ((0, 2), 2, 48.3777),
            ((0, 2), 1, 48.365),
        ]:
            xx, s = fit(which, jitter, p)
            print(
                "stress",
                which,
                jitter,
                np.round(xx, 3),
                round(s, 2),
                "predicted splits",
                np.round(np.diff(predict(xx)).ravel(), 2),
            )
    return x, loss, predict


def lithium(y, mu):
    # Control charts around the same line at fixed offsets. Compare the better
    # single predicted component to both, conditional on an absorption profile.
    w = np.arange(6679.0, 6715.001, 0.05)

    def fit(center):
        m = abs(w - center) < 3.4
        v = (w[m] / center - 1) * 299792.458
        yy = y[m] / np.median(y[m])
        design = np.stack(
            [np.ones(len(v)), v / 150] + [-np.exp(-0.5 * ((v - k) / 12) ** 2) for k in mu], axis=1
        )

        def rss(n):
            x = design[:, n]
            b = np.linalg.lstsq(x, yy, rcond=None)[0]
            return np.sum((yy - x @ b) ** 2), b

        r, b = rss([0, 1, 2, 3])
        one = min(rss([0, 1, 2])[0], rss([0, 1, 3])[0])
        score = (one - r) if min(b[-2:]) > 0 else 0.0
        return score, b[-2:]

    c0 = 6707.8
    score, depth = fit(c0)
    null = np.array([fit(w0)[0] for w0 in np.arange(6682.5, 6701.0, 0.5)])
    m = abs(w - c0) < 3.4
    v = (w[m] / c0 - 1) * 299792.458
    yy = y[m] / np.median(y[m])

    def residual(t):
        return yy - (t[0] + t[1] * v / 150 - t[2] * np.exp(-0.5 * ((v - t[3]) / t[4]) ** 2))

    best = min(
        np.sum(
            least_squares(
                residual,
                [1, 0, 0.2, init, 15],
                bounds=([-np.inf, -np.inf, 0, -120, 5], [np.inf, np.inf, 2, 120, 80]),
            ).fun
            ** 2
        )
        for init in [mu[0], np.mean(mu), mu[1]]
    )
    pred = np.stack(
        [np.ones(len(v)), v / 150] + [-np.exp(-0.5 * ((v - k) / 12) ** 2) for k in mu], axis=1
    )
    b = np.linalg.lstsq(pred, yy, rcond=None)[0]
    return score, depth, int(np.sum(null >= score)), best - np.sum((yy - pred @ b) ** 2)


def extra(a):
    for name, d in details(a).items():
        li = a["li" + name]
        print("Li I", name, "fixed-line score, depths, nearby exceedances")
        for block in [li] + list(np.array_split(li, 2)):
            print(lithium(np.median(block, axis=0), d["fit"][2::3]))


def scatter(t, angle, radius):
    # Limiting far-side geometry, coplanar, prograde. Incoming ray opposite
    # the line of sight rotated by angle. The dust is treated as distant
    # compared with the separation of the stars.
    m = POON.copy()
    m[3] += angle
    vk = np.sqrt(1.3271244e11 * (m[4] + m[5]) / (radius * 149597870.7))
    return 2 * m[-1] - velocities(t, m)[..., ::-1] + vk * np.sin(np.deg2rad(angle))


def dust_test(data, verbose=True):
    nights, _ = read_stamps()
    d = details(data)
    obs = np.array([v["fit"][2::3] for v in d.values()])
    sig = np.hypot([v["sd"][:2] for v in d.values()], 3.0)

    def pred(angle, radius):
        return np.array([scatter(t, angle, radius).mean(0) for t in nights])

    def residual(p):
        return ((pred(*p) - obs) / sig)[[0, 2]].ravel()

    fit = least_squares(residual, [30.0, 4.0], bounds=([-50.0, 0.5], [75.0, 10.0]))
    assert fit.success
    if verbose:
        for label, model, _ in PUBLISHED:
            direct = np.stack([velocities(t, model).mean(0) for t in nights])
            print(label, "four centroid cost", np.sum(((direct - obs) / sig)[[0, 2]] ** 2))
        print("angular sector, radius and cost", fit.x, fit.fun @ fit.fun)
        for p in [fit.x, (30.0, 5.0), (30.0, 1.0)]:
            print("scatter", p, pred(*p).round(2), np.sum(residual(p) ** 2))
    return fit.x, pred


def forecast(a):
    # Current direct light only. A range of clocks illustrates accumulated phase uncertainty.
    from datetime import timedelta

    trial, _, _ = experiment(a, False)
    alt = trial.copy()
    alt[0] = 48.365
    n = 188
    print("periastron at cycle 188 on illustrative clocks")
    for p in (POON, trial, alt, WINN, SILVIA):
        print(
            datetime(1995, 10, 9, 12, tzinfo=timezone.utc) + timedelta(days=float(p[1] + n * p[0]))
        )
    t = POON[1] + n * POON[0] + np.arange(-2, 3)
    print("illustrative JD minus 2450000", t)
    for p in [POON, trial, alt, WINN, SILVIA]:
        print("direct differences", np.round(abs(np.diff(velocities(t, p))).ravel(), 1))


def mirror_check(data):
    # A shared absolute zero cancels in a line separation. Compare the two
    # resolved nights only. These are sensitivity scores, not likelihood ratios.
    from scipy.optimize import minimize_scalar

    nights, _ = read_stamps()
    d = details(data)
    span = np.array([d[k]["span"] for k in ["UVES", "Mar12"]])
    sd = np.array([d[k]["sd"][2] for k in ["UVES", "Mar12"]])

    def calc(m):
        return np.array([np.mean(velocities(nights[i], m), axis=0) for i in [0, 2]])

    # Stress the published geometry at fixed masses. These are rectangular
    # parameter grids, not draws from a joint uncertainty distribution.
    alt = {}
    for label, model, steps in PUBLISHED:
        pair = calc(model)
        alt[label + " direct"] = np.diff(pair).ravel()
        for j,star in enumerate(("B","A")):
            alt[label + " " +star+" and mirror"] = 2*abs(pair[:,j]-model[-1])
        grid = []
        for signs in product([-1, 0, 1], repeat=4):
            m = model.copy()
            m[:4] += np.multiply(steps, signs)
            grid.append(np.abs(np.diff(calc(m))).ravel())
        print(
            label,
            "fixed mass grid min / max",
            np.round(np.vstack((np.min(grid, axis=0), np.max(grid, axis=0))), 2),
        )
    alt["reflected 30 deg, 5 AU"] = np.array(
        [np.mean(np.diff(scatter(nights[i], 30, 5))) for i in [0, 2]]
    )
    for alpha, p, tp, e, omega in [
        (0.1,48.3786,2353.48,.5794,9.8), (0.3,48.3781,2354,.5771,11.29),
        (2,48.3713,2354.32,.5716,12.04),(3,48.3691,2354.31,.5677,11.97),
    ]:
        print("Poon A1",alpha,np.diff(calc(np.r_[p,tp,e,omega,POON[4:]])).ravel())
    g=albedo=0.6
    phase = (1-g**2)/(1+g*g-2*g*np.cos(np.deg2rad(150)))**1.5
    efficiency = (1+1.65)*albedo*phase
    print("sky fractions and light per A", np.array([.036,.05])/efficiency,
          efficiency*np.sin(.05)*40/360)
    for day in (0,2):
        t=nights[day]
        print("mirror slope km/s per rad", (scatter(t,30.01,5)-scatter(t,29.99,5)).mean(0)/np.deg2rad(.02))
    for name, q in alt.items():
        print(
            name,
            q.round(1),
            "separation costs at 3, 7 km/s per line",
            [round(float(np.sum((q - span) ** 2 / (sd**2 + 2 * floor**2))), 2) for floor in [3, 7]],
        )

    def loss(t):
        p = POON.copy()
        p[1] = t
        return np.sum((np.diff(calc(p)).ravel() - span) ** 2 / (sd**2 + 18))

    p = minimize_scalar(loss, bounds=(2351, 2355), method="bounded", options={"xatol": 1e-8})
    print("phase-only best, cost", p.x, p.fun)
    for tp in (2354.18, p.x):
        m = POON.copy()
        m[1] = tp
        print(
            "phase-only",
            tp,
            "historical A cost",
            np.sum(((velocities(A[:, 0], m)[:, 1] - A[:, 1]) / np.hypot(A[:, 2], 1.0)) ** 2),
        )
    for name, y in d.items():
        print(name, "local-grid peak separation", np.diff(y["choices"][-1])[0])


def audit(data, verbose=True):
    import csv
    import io

    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        [
            "night",
            "jd_mid",
            "blue_kms",
            "blue_scale",
            "red_kms",
            "red_scale",
            "split_kms",
            "split_scale",
            "blue_ccf_width",
            "red_ccf_width",
            "trough_score",
            "single_99",
            "worst_exceedances_per_8192",
            "tier",
        ]
    )
    nights, later = read_stamps()
    marks = details(data)
    results = []
    for i, (key, z) in enumerate(unpack(data).items()):
        d = marks[key]
        s, t, n, rec = power(z, data["uv0"])
        fit = d["fit"]
        if verbose:
            print(
                key,
                "mean velocities, separation, profile widths",
                fit[[2, 5]],
                d["span"],
                fit[[3, 6]],
            )
            print("wavelength jackknife, total scales", d["err"], d["sd"])
            print("alternates, halves, maxima", d["choices"].round(2).tolist())
            print(
                "score, threshold, counts and recoveries",
                round(float(s), 3),
                round(float(t), 3),
                n,
                np.round(rec, 4),
            )
        results.append(s > t)
        writer.writerow(
            [key, f"{nights[i].mean() + 2450000:.5f}"]
            + [
                f"{v:.2f}"
                for v in [
                    fit[2],
                    d["sd"][0],
                    fit[5],
                    d["sd"][1],
                    d["span"],
                    d["sd"][2],
                    fit[3],
                    fit[6],
                    s,
                    t,
                ]
            ]
            + [max(n), "established" if s > t else "inconclusive"]
        )
    assert results == [True, False, True]
    return out.getvalue()


def cross_checks(a, verbose=False):
    # Drop the whole block containing Herbst et al. (2008) Fig 3. For UVES
    # this is [6400,6480) A. Both HIRES setups place it in order 55.
    for (key, z), j in zip(unpack(a).items(), [19, 74 - 55, 73 - 55], strict=True):
        rest = np.delete(z, j, axis=0)
        y = combine(rest)
        mu = linefit(y, peaks(y))[2::3]
        halves = [peaks(combine(block)) for block in np.array_split(z, 2)]
        if verbose:
            print(
                "outside 6440-6450",
                key,
                mu.round(2),
                "spread",
                round(float(np.diff(mu)[0]), 2),
                "trough",
                round(float(valley(y)), 2),
                "full-band half peaks",
                np.array(halves),
            )
        if key != "Mar10":
            assert all(blue < -8 and red > 50 for blue, red in [mu, *halves])
    marks = details(a)
    for night in ["10", "12"]:
        mu = marks["Mar" + night]["fit"][2::3]
        height = np.array(
            [np.interp(mu, V, row) - np.median(row[abs(V) > 130]) for row in a["slit" + night]]
        )
        assert height.shape == (7, 2) and (height.argmax(axis=0) == 3).all()
        if night == "12":
            assert np.max(np.abs(height[[0, -1]]/height[3])) < 0.065
        if verbose:
            print("slit offsets -6 to +6 step 2, March", night, (height / height[3]).round(2))
    if not verbose:
        return

    # No freedom to shift either center. A real A profile with an additional
    # 8 km/s Gaussian broadening. Normalize to the observed composite height.
    z = unpack(a)["Mar10"]
    observed, _, noise, ctrl = nulls(z, a["uv0"], [])
    g = gaussian_filter1d(ctrl, 4.0)
    center = loc(g)
    t = read_stamps()[0][1]
    models = [(label, velocities(t, model).mean(0)) for label, model, _ in PUBLISHED]
    models.append(("reflected", scatter(t, 30, 5).mean(0)))
    models.append(("Winn printed",velocities(t,PRINTED).mean(0)))
    for label, mu in models:
        blue, red = [np.interp(V - v + center, V, g) for v in mu]
        for ratio in (1, 0.5, 0.25):
            pulse = blue + ratio * red
            simulated = noise + pulse * (combine(z).max() / pulse.max())
            weak = valley(simulated) <= observed
            use = (V>=-100)&(V<=120)
            pos = V[use][simulated[:,use].argmax(1)]
            joint = int((weak & (pos>=0) & (pos<=8)).sum())
            print("weak trough, also peak 0..8 / 8192",label,ratio,weak.sum(),joint)
            if ratio in (1,0.25) and label in ("Poon","Silvia & Agol"):
                assert joint == (0 if label=="Silvia & Agol" else 117 if ratio==1 else 4773)



def mirror_symmetry(data):
    """Retrospective tests independent of orbit phase. Only the two resolved nights."""
    from scipy.optimize import brentq, minimize_scalar

    u = unpack(data)
    marks = details(data)
    rows, widths = [], []
    for key in ("UVES", "Mar12"):
        z, mark = u[key], marks[key]
        mu = mark["fit"][2::3]
        sx = ([standardized(data["uv1"]), standardized(data["uv2"]),
               (standardized(data["1alt"])+standardized(data["2alt"]))/np.sqrt(2)]
              if key == "UVES" else [standardized(row) for row in data["12"][1:]])
        def difference(block):
            p = linefit(combine(block), mu)
            return p[6] - p[3]
        dk = [difference(np.delete(z, i, axis=0)) for i in range(len(z))]
        ds = [difference(row) for row in sx + list(np.array_split(z, 2))]
        widths.append([difference(z), np.std(dk)*np.sqrt(len(z)-1), min(ds), max(ds)])
        rows.append([*mu, *mark["sd"][:2]])
    blue, red, sb, sr = np.array(rows).T

    def cost(q):
        # Each night has a free orbital speed. For direct B (blue) and A
        # (red), enforce momentum balance. A static axial copy requires q=1.
        centers = (q*blue+red)/(1+q)
        var = (q*q*(sb*sb+9)+sr*sr+9)/(1+q)**2
        cov = np.diag(var) + 1.5**2  # shared systemic velocity uncertainty
        y = centers - 18.6
        return y@np.linalg.solve(cov, y)

    fit = minimize_scalar(cost, bounds=(0.3, 3), method="bounded")
    def step(x):
        return cost(x)-fit.fun-1
    assert fit.success
    return (np.array(widths), np.array([(red-18.6)/(18.6-blue), (red+blue)/2,
                                        (red+1.2*blue)/2.2]),
            np.array([fit.x, brentq(step, .3, fit.x), brentq(step, fit.x, 3),
                      cost(1), cost(1.2)]))

def observable_windows():
    """Planning examples only. Grid extrema are not confidence bounds."""
    days = np.array([datetime(2027, 2, j, 8, tzinfo=timezone.utc).timestamp()/86400
                     + 2440587.5 - 2450000 for j in (7, 12)])
    samples = np.r_[days-.03125, days, days+.03125]
    rows = []
    for name, model, steps in PUBLISHED:
        grid = []
        for shifts in product([-1, 0, 1], repeat=4):
            p = model.copy()
            p[:4] += np.multiply(steps, shifts)
            grid.append(np.abs(np.diff(velocities(samples, p))).reshape(3, 2))
        rows.append([np.abs(np.diff(velocities(days, model))).ravel(),
                     np.min(grid, axis=(0,1)), np.max(grid, axis=(0,1))])
    return days, np.array(rows)

def verify(a):
    widths, centers, profile = mirror_symmetry(a)
    np.testing.assert_allclose(widths, [[9.91, 2.14, 8.75, 10.97],
                                         [-0.37, 2.03, -3.82, 2.98]], atol=.02)
    np.testing.assert_allclose(centers, [[1.225, 1.184], [22.50, 23.00], [18.99, 18.25]], atol=.006)
    np.testing.assert_allclose(profile, [1.203, 1.054, 1.377, 1.974, .022], atol=.003)
    print("Red minus blue widths, apparent ratios and centers, q profile", widths, centers, profile)
    days, windows = observable_windows()
    np.testing.assert_allclose(windows[:, 0], [[35.50, 123.06], [27.30, 114.06],
                                                [112.10, 30.82]], atol=.02)
    assert windows[0,2,0] < windows[2,1,0] and windows[0,1,1] > windows[2,2,1]
    print("UTC dates JD-2450000, direct splits, grid limits", days, windows)

    winn_check()
    assert [loc(combine(standardized(z))) for z in a["10"]] == [4]*4
    assert len(a["uv1"]) == len(a["uv2"]) == 24
    assert a["fiber"].shape == (24, 7) and a["rvs"].shape == (13, len(V))
    assert np.max(a["fiber"][:21, 3]) < 5 and 19 <= np.median(a["fiber"][:21, 4]) <= 21
    assert np.sum(a["gaia"][:, 1] < 15.3) == 7
    assert np.all(a["gaia"][:, 2] == 2048)
    assert np.median(a["tr2013"][:, 1]) < 1
    # Check signs, both independent benchmark nights, and the blind March 2012 recovery.
    for k, v in [("uv0", 9.0), ("uv3", 12.3)]:
        y = combine(standardized(a[k]))
        assert abs(loc(y) - v) < 2.2
    b = bright(a)
    assert abs(b[0, 2] - 39.9) < 5 and np.all(b[:, 2] > 28)
    for k in ["uv0", "uv3", "uv4", "feros12", "2012", "2014", "2020"]:
        y = combine(standardized(a[k]))
        assert valley(y) / y.max() < 0.12
    d = details(a)
    assert all(d[k]["fit"][2] < 0 < d[k]["fit"][5] for k in ["UVES", "Mar12"])
    np.testing.assert_allclose([v["span"] for v in d.values()], [77.12, 39.57, 104.51], atol=0.08)
    np.testing.assert_allclose([v["sd"][2] for v in d.values()], [4.38, 5, 9.80], atol=0.1)
    # Synthetic grid and three published direct-light forecasts.
    assert peaks(np.exp(-0.5 * ((V + 40) / 9) ** 2) + 0.9 * np.exp(-0.5 * ((V - 70) / 9) ** 2)) == [
        -40,
        70,
    ]
    assert abs(relative_speed() - 78.574) < 0.002
    x, cost, predict = experiment(a, False)
    np.testing.assert_allclose(np.diff(predict(POON)).ravel(), [115.86, 39.92, 74.35], atol=0.02)
    np.testing.assert_allclose(np.diff(predict(SILVIA)).ravel(), [85.86, 66.96, 103.81], atol=0.02)
    np.testing.assert_allclose(np.diff(predict(PRINTED)).ravel(), [49.96, 80.99, 120.07], atol=0.02)
    np.testing.assert_allclose(np.diff(predict(WINN)).ravel(), [118.52,37.73,69.72],atol=.02)
    for ref, expected, mirror_cost in [(WINN, 61.64, 51.67), (SILVIA, 1.98, 4.17), (POON, 51.80, 43.24)]:
        vals = np.array([v["fit"][2::3] for v in d.values()])
        scales = np.hypot([v["sd"][:2] for v in d.values()], 3.0)
        blue = predict(ref)[:, 0]
        mirror = np.c_[blue, 2*ref[-1]-blue]
        np.testing.assert_allclose(np.sum(((mirror-vals)/scales)[[0, 2]]**2),
                                   mirror_cost, atol=.03)
        np.testing.assert_allclose(
            np.sum(((predict(ref) - vals) / scales)[[0, 2]] ** 2), expected, atol=0.03
        )
    assert 2352.4 < x[1] < 2352.8 and 4 < cost < 4.6
    angles, prediction = dust_test(a, False)
    assert 31 < angles[0] < 32 and 5 < angles[1] < 5.5
    np.testing.assert_allclose(prediction(30.0, 5.0)[0], [-16.98, 62.28], atol=0.02)
    assert [
        lithium(np.median(a["li" + key], axis=0), v["fit"][2::3])[3] < 0 for key, v in d.items()
    ] == [True] * 3


CHECKSUMS = {
    "velocities.npz": "c2be00b7a50fdfde8d42bbb977ef1fc70afb6250ddbc8c05e329ba9e4664874a",
    "observations.json.gz": "b900b519948896f238d9f427273c5d5e723f35652cc152bc9418a424a0c2c805",
}


def main():
    import argparse
    import hashlib

    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--figure")
    parser.add_argument("--table")
    args = parser.parse_args()
    for name, sha in CHECKSUMS.items():
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == sha, name
    with np.load("velocities.npz", allow_pickle=False) as source:
        a = {k: source[k] for k in source}
    verify(a)
    cross_checks(a, args.details)
    report = audit(a, args.details)
    if args.details:
        ancillary(a)
        extra(a)
        experiment(a)
        mirror_check(a)
        dust_test(a)
        forecast(a)
    if args.table:
        Path(args.table).write_bytes(report.encode())
    if args.figure:
        from plot import draw

        draw(a, args.figure)
    print("PASS | KH 15D | 77 and 105 km/s double profiles. March 10 inconclusive.")


if __name__ == "__main__":
    main()
