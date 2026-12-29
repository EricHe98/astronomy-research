"""Interrogate the frozen prediction. No trial here replaces a target time or the primary model."""

from itertools import product

import numpy as np
from assess import comparison, detrend, injected, membership, signal, variables
from eclipses import DAY, catalog
from geometry import early, incl
from orbits import C, GSUN, analytic, centers, fit, reflex
from scipy.optimize import brentq


def rms(y):
    return np.sqrt(np.mean(y * y, axis=0))


def hold(v, arr, group):
    # Estimate nuisance parameters entirely outside each held block.
    X = variables(v)[:, :4] / v[:, -1, None]
    z = arr / v[:, -1, None]
    out = np.zeros_like(z)
    for g in np.unique(group):
        test = group == g
        beta = np.linalg.lstsq(X[~test], z[~test], rcond=None)[0]
        out[test] = z[test] - X[test] @ beta
    return np.sqrt((out**2).sum(0) / sum(v[:, -1] ** -2))


def simulations(raw, v, lt, dy, rv_order=True):
    print("RV ordering" if rv_order else "Paper prose ordering")
    # A small empirical template library, not 8192 independent sets of photons.
    blocks = membership(v)
    r = detrend(v, v[:, 3] - lt)
    m = detrend(v, dy)
    w = v[:, -1] ** -2

    def gain(z):
        # The signal is orthogonal to both nuisance lines. Project again
        # explicitly in each resample as a check of the identical fit.
        return (2 * detrend(v, z).T - m) @ (w * m)

    target = gain(r)
    patterns = np.array(list(product([-1, 1], repeat=6)))
    signed = gain(r[:, None] * patterns[:, blocks].T)
    print(
        "restricted sign patterns",
        sum(signed >= target - 1e-7),
        len(signed),
        "observed gain",
        round(target, 2),
    )
    rng = np.random.default_rng(490907)
    counts = []
    for sectors in [(39, 66), (91, 92, 93)]:
        library = []
        for s in sectors:
            a = raw[f"v{s}"]
            j = injected(a, s, rv_order=rv_order)
            err = j[j[:, 5] == 1]
            mid = (a[0, 0] + a[0, -1]) / 2
            library.extend([err[err[:, 2] <= mid, 4], err[err[:, 2] > mid, 4]])
            print("off eclipse", s, len(err), len(j), "max error", abs(err[:, 4]).max().round(3))
        n = 8192
        support = 0.0
        z = np.zeros((len(v), n))
        for b in range(6):
            ok = blocks == b
            bank = []
            for h in library:
                assert len(h) > 0
                u = np.interp(np.linspace(0, 1, sum(ok)), np.linspace(0, 1, len(h)), h)
                bank.append(u * max(0.25 / rms(u), 1.0))
            # m is orthogonal to the nuisance space. Each signed block
            # can maximize its linear contribution independently.
            support += np.max(np.abs(np.array(bank) @ (w[ok] * m[ok])))
            z[ok] = np.array(bank)[rng.integers(len(bank), size=n)].T * rng.choice([-1, 1], size=n)
        for factor in [1, 3, 10]:
            g = gain(z * factor)
            bound = 2 * factor * support - w @ (m*m)
            print("support ceiling", round(bound, 2))
            assert g.max() <= bound + 1e-6 and bound < target
            print(
                "null",
                sectors,
                "error multiplier",
                factor,
                "max gain",
                round(g.max(), 1),
                "exceed",
                sum(g >= target),
                n,
            )
            if factor == 1:
                counts.append(sum(g >= target))
    return np.array([sum(signed >= target - 1e-7), *counts])


def travel_speed(v, delays):
    """Difference of consecutive sector slopes, as apparent velocity (km/s).

    A constant and linear trend vanish separately for each eclipse type.
    Weight both time and delays identically. Non-overlapping groups make
    each secant a convex combination of cross-sector pairwise secants,
    hence bounded by the extrema of d(delay)/dt for pure light travel.
    """
    speeds, sensitivity = [], []
    for parity in (0, 1):
        m = v[:, 1] % 2 == parity
        t = v[m, 2]
        g = v[m, 0, None] == [91, 92, 93]
        assert g.any(axis=0).all() and np.all(np.diff(v[m, 0]) >= 0)
        w = g / v[m, -1, None]**2
        w /= w.sum(axis=0)
        # Coefficients of the three means (minutes), using dates in days.
        dt = np.diff(t @ w)
        a = C / DAY * np.array([1 / dt[0], -sum(1 / dt), 1 / dt[1]])
        speeds.append(a @ (w.T @ delays[m]))
        sensitivity.append(abs(a).sum())  # km/s per minute of bounded sector bias
    return np.asarray(speeds), np.asarray(sensitivity)


def timing(v, raw, x):
    y = v[:, 3]
    lt, dy, an = signal(v, x)
    print("primary O-C versus travel pp (min)", np.ptp(detrend(v, y - lt)), np.ptp(detrend(v, dy)))
    print("free gain on travel alone", comparison(v, y, 0.0, lt).round(3))
    print("no travel or perturbation", comparison(v, y, 0.0, dy).round(3))
    g = membership(v)
    for group in (g, v[:, 0]):
        print(
            "cross prediction, travel / full",
            hold(v, np.column_stack([y - lt, y - lt - dy]), group).round(3),
        )
        a = np.array(
            [
                comparison(v[b], y[b], lt[b], dy[b])[0]
                for b in (group != k for k in np.unique(group))
            ]
        )
        print("delete-block scales", a.round(4), "jackknife SE", np.std(a) * np.sqrt(len(a) - 1))
    for idx in range(14, 19):
        ok = np.isfinite(v[:, idx])
        print(
            "alternative",
            idx,
            sum(ok),
            comparison(v[ok], y[ok] + v[ok, idx], lt[ok], dy[ok])[[0, 4, 5]].round(4),
        )
    # Slopes/steps for each sector are extra nuisances shared by both minima.
    X = variables(v)
    for step in (True, False):
        A = X[:, :4]
        for s in (92, 93):
            A = np.column_stack([A, (v[:, 0] == s)[:, None] * X[:, : (1 if step else 2)]])
        w = 1 / v[:, -1, None]
        z = np.column_stack([y - lt, y - lt - dy]) * w
        err = z - w * A @ np.linalg.lstsq(w * A, z, rcond=None)[0]
        print("sector steps, slopes?", not step, np.sqrt((err**2).sum(0) / (w**2).sum()).round(4))
    # Evaluate phases against the analytic approximation at its own accuracy.
    scores = []
    for delta in np.arange(720) * x[0] / 720:
        test = x.copy()
        test[1] += delta
        scores.append(comparison(v, y, reflex(v[:, 2], test)[1], analytic(v[:, 2], test))[2])
    print(
        "analytic phases <= nominal",
        np.count_nonzero(np.array(scores) <= scores[0] + 1e-7),
        len(scores),
    )
    # DID NOT pass the frozen mask. Project onto the lines trained on clean times only.
    other = np.vstack([catalog(s, raw[f"v{s}"], quality=False) for s in [91, 92, 93]])
    extra = other[(other[:, 12] == 1) & ~np.isin(other[:, 1], v[:, 1])]
    l, d, _ = signal(extra, x)
    design = variables(v)[:, :4]
    beta = np.linalg.lstsq(design / v[:, -1, None], (y - lt - dy) / v[:, -1], rcond=None)[0]
    missing = extra[:, 3] - l - d - variables(extra)[:, :4] @ beta
    print(
        "post hoc bit 2048 admitted, measured minus forecast (min)",
        np.c_[extra[:, 1], missing].round(3),
    )
    return missing


def physics(raw, e, v, x):
    lt, dy, _ = signal(v, x)
    print("S13 stack, RV then prose", early(raw["v13"]), early(raw["v13"], rv_order=False))
    X = np.c_[np.ones(len(v)), v[:,1]-v[:,1].mean(), v[:,1]%2] / v[:,19,None]
    for data in (v[:,3],lt+dy):
        print("weighted 2025 secondary offset", np.linalg.lstsq(X,data/v[:,19],rcond=None)[0][-1])
    for s in [39, 66, 91, 92, 93]:
        a = raw[f"v{s}"]
        use = e[(e[:, 0] == s) & (e[:, 12] == 1)]
        X = np.c_[np.ones(len(use)), use[:,1]-use[:,1].mean(), use[:,1]%2]
        print("secondary offset min",s,np.linalg.lstsq(X, use[:,3],rcond=None)[0][-1])
        i = np.array([incl(a, row)[0] for row in use])
        mid = (a[0, 0] + a[0, -1]) / 2
        print(
            s,
            "median depth, fitted halfwidth, inclination (all and halves)",
            np.round(
                [
                    np.median(use[:, 6]),
                    np.median(use[:, 5]),
                    np.median(i),
                    np.median(i[use[:, 2] < mid]),
                    np.median(i[use[:, 2] >= mid]),
                ],
                5,
            ),
        )
    shifts = []
    for kw in [
        {},
        {"scale": 0.98},
        {"scale": 1.02},
        {"dilute": 0.86},
        {"dilute": 1.0},
        {"u": 0.20},
        {"u": 0.50},
        {"es": 0},
        {"rv_order": False},
    ]:
        b = np.array([incl(raw[f"v{int(row[0])}"], row, **kw) for row in v])
        shifts.append(b[:, 1])
        print(
            "disk fit",
            kw,
            "inclination, largest shift, scale, rms",
            np.round(
                [
                    np.median(b[:, 0]),
                    max(abs(b[:, 1])),
                    *comparison(v, v[:, 3] + b[:, 1], lt, dy)[[0, 5]],
                ],
                4,
            ),
        )
    speed, _ = travel_speed(v, v[:, 3, None] + np.asarray(shifts).T)
    envelope = np.column_stack([speed.min(axis=1), speed.max(axis=1)])
    print("disk-profile apparent velocity changes (km/s)", envelope.round(2))
    np.testing.assert_allclose(envelope, [[-55.97, -51.94], [-66.60, -63.46]], atol=0.03)
    bad = np.isin(v[:,1], [770,783])
    print("partial flanks", v[bad,1], shifts[0][bad],
          "RMS without", comparison(v[~bad], v[~bad,3],lt[~bad],dy[~bad])[5])
    conservative = v.copy()
    conservative[:, -1] = np.hypot(v[:, -1], np.max(np.abs(shifts), axis=0))
    print(
        "extra disk-model floor, median sigma",
        np.median(conservative[:, -1]),
        "scale, costs, RMS",
        comparison(conservative, v[:, 3], lt, dy).round(4),
    )
    # Hold the RV clock, light time and angles fixed. Substitute both Gaia inner
    # masses and test the Gaia lower limit, RV-compatible masses and nominal M3.
    f = 86400*x[0]*x[4]**3*(1-x[2]**2)**1.5/(2*np.pi*GSUN)
    from orbits import geometry
    limits = [brentq(lambda m: (m*np.sin(angle))**3/(4.2369284+m)**2-f,0.01,3)
              for angle in (np.pi/2, geometry()[0])]
    for kw in [
        *(dict(inner=(2.0564764,2.180452),m3=m) for m in limits),
        dict(inner=(2.0564764,2.180452), m3=0.80262095),
        dict(inner=(2.0564764,2.180452), m3=1.062),
        dict(m3=0.96),
        dict(m3=1.17),
        dict(mut=24),
        dict(mut=28.8),
        dict(i1=83.3),
        dict(e1=0),
        dict(omega1=149),
        dict(omega1=153),
        dict(omega1=157),
        dict(tol=1.0e-12),
    ]:
        _, alt, _ = signal(v, x, **kw)
        print(
            "dynamics",
            kw,
            "scale, rms, max change (s)",
            np.round(
                [*comparison(v, v[:, 3], lt, alt)[[0, 5]], 60 * max(abs(detrend(v, alt - dy)))], 6
            ),
        )


def velocities(d, v, models):
    x = models["Joint"]
    t, i, _, _, use = centers(d)
    for opt in [
        dict(inst=0),
        dict(inst=0,fix=142.01),
        dict(inst=0,fix=143.24),
        dict(inst=1),
        dict(fix=142.01),
        dict(fix=models["Gaia"][0]),
        dict(q=1.065),
        dict(q=1.079),
        dict(gfloor=0, cfloor=0),
        dict(gfloor=2, cfloor=0.8),
        dict(precession=-1.35),
        dict(precession=1.1),
        dict(precession=1.35),
        dict(precession=3),
        {},
    ]:
        p, cost = fit(d, **opt)
        # Advance the argument as well as the epoch to the nominal pericenter.
        tp = p[1] + 7 * p[0]
        p[3] += opt.get("precession", 0) * (tp - 59760) / 365.25
        l, b, _ = signal(v, p)
        print(
            "RV",
            opt,
            "P, cost, Tperi, scale, rms",
            np.round([p[0], cost, tp, *comparison(v, v[:, 3], l, b)[[0, 5]]], 4),
        )
    # Compare two groupings defined by gaps, including the whole CHIRON campaign.
    for gap in [60, 1]:
        ix = np.argsort(t[use])
        a = d[use][ix]
        block = np.cumsum(np.r_[0, np.diff(a[:, 0]) > gap])

        def leave(g):
            sub = a[block != g]
            inst = np.unique(sub[:, 1])
            return fit(sub, inst=int(inst[0]) if len(inst) == 1 else None)[0]

        vals = np.array([leave(g) for g in np.unique(block)])
        print(
            "RV gap",
            gap,
            len(vals),
            "P range, jackknife SE, Tperi range",
            np.round(
                [
                    min(vals[:, 0]),
                    max(vals[:, 0]),
                    np.std(vals[:, 0]) * np.sqrt(len(vals) - 1),
                    np.min(vals[:, 1] + 7 * vals[:, 0]),
                    np.max(vals[:, 1] + 7 * vals[:, 0]),
                ],
                5,
            ),
        )
    f = 86400 * x[0] * x[4] ** 3 * (1 - x[2] ** 2) ** 1.5 / (2 * np.pi * GSUN)
    print(
        "mass function, edge-on min M, Keplerian i for 1.062",
        f,
        brentq(lambda m: m**3 / (m + 5.3) ** 2 - f, 0.01, 5),
        np.rad2deg(np.arcsin((f * 6.362**2) ** (1 / 3) / 1.062)),
    )
    # Seek competing cycle counts. Refit all free static parameters from dispersed seeds.
    modes = []
    for p in np.linspace(135.01, 150.99, 33):
        for shift in [-31.0, 0.0, 31.0]:
            init = np.array([p, 59792 + shift, 0.46, 200.0, 13.0, -17.0, -17.0])
            trial, c = fit(d, initial=init)
            if not any(abs(trial[0] - u) < 0.003 for u, z in modes):
                modes.append((trial[0], c))
    print("distinct static fits P, cost", np.round(sorted(modes, key=lambda z: z[1])[:5], 3))


def phase_check(v, x):
    """Retrospective shift of the entire outer orbit at fixed shape and free dynamical scale."""
    from orbits import geometry
    from scipy.interpolate import CubicSpline
    from scipy.optimize import minimize_scalar

    i = geometry()[0]
    f = 86400 * x[0] * x[4] ** 3 * (1 - x[2] ** 2) ** 1.5 / (2 * np.pi * GSUN)
    m = brentq(lambda m: (m * np.sin(i)) ** 3 / (m + 5.3) ** 2 - f, 0.01, 5)
    lt, dy, _ = signal(v, x, m3=m)
    print(
        "RV-consistent i2, M3, scale, rms",
        np.round([np.degrees(i), m, *comparison(v, v[:, 3], lt, dy)[[0, 5]]], 5),
    )
    grid = np.arange(-6.0, 6.1, 1.0)
    curves = []
    for delta in grid:
        z = x.copy()
        z[1] += delta
        curves.append(signal(v, z)[:2])
    spline = CubicSpline(grid, np.array(curves))
    for sel in [
        np.ones(len(v), bool),
        *(v[:, 0] != k for k in [91, 92, 93]),
        *(v[:, 1] % 2 == k for k in [0, 1]),
    ]:

        def prof(delta):
            l, b = spline(delta)
            return comparison(v[sel], v[sel, 3], l[sel], b[sel])[3]

        r = minimize_scalar(prof, bounds=(-5, 5), method="bounded")
        assert r.success
        print("phase sample, shift (days), scaled chi2", sum(sel), round(r.x, 4), round(r.fun, 4))
        if np.all(sel):
            z = x.copy()
            z[1] += r.x
            l, b, _ = signal(v, z)
            assert abs(comparison(v, v[:, 3], l, b)[3] - r.fun) < 0.03


def tilt(raw, v, models, details=False):
    """Retrospective depth and width comparison within sectors and eclipse types."""
    from geometry import shape_data, shape_model

    def score(observed, forecasts, subset=True):
        use = np.isfinite(observed) & subset
        sector, half, t = v[use, :3].T
        labels = 2 * (sector - 91) + half % 2
        groups = np.unique(labels)[:, None] == labels
        # Remove a free log normalization for every sector and eclipse type.
        y = np.log(np.array([observed, *forecasts])[:, use])
        data, *pred, trend = np.array([
            z - groups.T @ ((groups @ z) / groups.sum(1)) for z in [*y, t]
        ])
        line = trend * (trend @ data) / (trend @ trend)
        scale = (data @ pred[0]) / (pred[0] @ pred[0])
        return np.array([len(data), scale, *[100*rms(data-p) for p in [0, line, *pred]]])

    joint = models["Joint"]
    pred = [shape_model(v, x) for x in models.values()]
    pred.append(shape_model(v, joint, reverse_node=True))
    depths, widths = zip(*pred)
    data, half = shape_data(raw, v)
    print("Shape tests N, scale, log RMS × 100 (constant, line, joint, Gaia, Zasche, reverse)")
    print("depth", score(data, depths).round(4))
    print("half-width", score(half, widths).round(4))
    print("Sector 91 endpoints, depth %")
    for k in [749, 750, 760, 761]:
        j = np.flatnonzero(v[:,1] == k).item()
        print(k, np.round(100*np.array([data[j], *(p[j] for p in depths)]), 4))
    if details:
        for group in [v[:, 0], v[:, 1] % 2]:
            for g in np.unique(group):
                print("depth group", g, score(data, depths, group == g).round(4))
        print("depth without 91", score(data, depths, v[:, 0] != 91).round(4))
        for col in [2, 3, 9]:
            print("depth aperture", col, score(shape_data(raw, v, col)[0], depths).round(4))
        for kw in [dict(i1=83.3), dict(omega1=153), dict(rv_order=False), dict(m3=1.113)]:
            print("depth model", kw, score(data, [shape_model(v, joint, **kw)[0]]).round(4))
    return score(data, depths)
