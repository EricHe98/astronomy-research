"""Offline replay from registered local SCI/DQ samples and measured field controls."""

import numpy as np
import pandas as pd

from aperture import ap, extract
from scene import STARS, design, load, solve

B = "F435W"
V = "F555W"
I = "F814W"
FILT = (B, V, I)


def epoch(g, k, z):
    c = design(g, k, z)
    f, e, chi, nu = solve(c)
    v = g.f.str[:6].to_numpy()
    groups = np.unique(v)

    def at(take):
        return solve([a for a, b in zip(c, take, strict=True) if b])[0][0]

    visits = np.array([at(v == i) for i in groups])
    jk = np.array([at(v != i) for i in groups]) if len(groups) > 1 else np.zeros(1)
    scatter = np.std(jk) * np.sqrt(len(jk) - 1)
    floor = np.hypot(max(scatter, e[0]), 2)
    return {
        "f": f,
        "formal": e,
        "jk": scatter,
        "s": floor,
        "visits": visits,
        "chi": chi,
        "dof": nu,
        "mjd": np.average(g.mjd, weights=g.exp),
        "short": solve(c, 7.6)[0][0],
        "count": len(g),
    }


def replay():
    frames, k, z = load()
    a = pd.read_csv("field.csv.gz")
    d = a[a.band != "2006-F555W"]
    acs = frames[frames.f.str.startswith("j")]
    assert len(acs) == 168 and (acs.focus == 0).sum() == 64
    assert len(frames) == 188 and frames.f.nunique() == 188
    assert np.array_equal(
        frames.offset.values, np.r_[0, np.cumsum(frames["count"].values)[:-1]]
    )
    assert frames["count"].sum() == len(z) and (frames.ties >= 6).all()
    assert frames.sha.str.len().eq(64).all()
    assert set(frames.f[frames.mjd > 60000]) == set(
        frames.f[frames.band.str.startswith("2025")]
    )
    use = d[(d.band == "2016-" + V) & (d.flux < 100)].id
    ids = a[(a.band == "2016-" + V) & (a.kind == "star") & a.id.isin(use)].id
    assert len(ids) == 82
    offsets = a[(a.band == "2016-" + V) & (a.kind == "offset")].id
    assert len(offsets) == 99
    ann = a.pivot(index="id", columns="band", values="ap")
    ctrl = d.pivot(index="id", columns="band", values="flux")
    response = {}
    for lab, g in d.groupby("band"):
        if not lab.endswith(V) or lab.startswith("2020"):
            continue
        u = g.change / g.input
        response[lab] = np.nanmedian(u)
        print(
            "donors",
            lab,
            u.notna().sum(),
            np.nanpercentile(u, [10, 50, 90]),
            u[g.id == 0].iat[0],
        )
        if lab == "2025-" + V:
            r = response[lab]
            passed = (
                u.notna().sum() >= 0.8 * 204
                and 0.65 <= r <= 1.20
                and abs(u[g.id == 0].iat[0] - r) <= 0.25
                and abs(r - response["2019-" + V]) <= 0.15
            )
            print("injection gate", passed)
            assert passed
    results = {}
    images = {}
    for label, g in list(frames.groupby("band")) + [
        ("pre-" + V, frames[(frames.mjd < 55000) & frames.band.str.endswith(V)])
    ]:
        res = epoch(g, k, z)
        results[label] = res
        if label in ann and not label.startswith("2020"):
            m = extract(g, None, z)[0][0]
            images[label] = m
            np.testing.assert_allclose(ap(m), ann.loc[0, label], atol=0.01)
        print(
            label,
            np.round(
                [
                    res["mjd"] - 55967.4,
                    res["f"][0],
                    res["formal"][0],
                    res["jk"],
                    res["s"],
                    res["short"],
                    res["chi"] / res["dof"],
                ],
                3,
            ),
            res["f"][1:5].round(1),
            res["visits"].round(1),
        )
        if label.startswith("2025"):
            for which in [np.arange(len(g)) % 2, (g.f.str[4:6].astype(int) % 2).values]:
                print(
                    "split",
                    label,
                    [
                        np.round(solve(design(g[which == i], k, z))[0][0], 2)
                        for i in (0, 1)
                    ],
                )

    def rms(x):
        assert np.isfinite(x).all()
        return np.mean(x * x) ** 0.5

    tests = {}
    for band in FILT:
        for year in ("2005", "2019"):
            start = year + "-" + band
            base = results["pre-" + V if start == "2005-" + V else start]
            end = "2025-" + band
            late = results[end]
            diff = late["f"][0] - base["f"][0]
            sig = np.hypot(late["s"], base["s"])
            delap = ann[end] - ann[start]
            apfloor = rms(delap[ids])
            print(
                "ap",
                start,
                delap[0],
                apfloor,
                delap[0] / apfloor,
                np.sum(abs(delap[ids]) >= abs(delap[0])),
                rms(delap[offsets]),
            )
            if band == V:
                change = ctrl[end] - ctrl[start]
                sig = max(sig, rms(change[ids]))
                print(
                    "field",
                    start,
                    rms(change[ids]),
                    np.sum(abs(change[ids]) >= abs(diff)),
                    rms(change[offsets]),
                    "scaled",
                    late["f"][0] / response[end] - base["f"][0] / response[start],
                )
            sig = np.hypot(sig, 0.1 * diff)
            print("fit", start, diff, sig, diff / sig)
            tests[start] = (diff, sig, delap[0], apfloor)
    return results, images, tests


def location(g, k, z):
    """Retrospective, fixed mask and weights. Refit sky and all neighbours at each trial."""
    from scipy.optimize import minimize

    from scene import profiles

    c = design(g, k, z)
    blocks, chi0, dof = solve(c, detail=True)
    # Project out nuisance light at fixed positions. Vary the central source only.
    mats = []
    targets = []
    det = []
    for row, (p, _, _), block in zip(g.itertuples(), c, blocks, strict=True):
        a, b, y, err, ok = block
        j = np.array([[row.a, row.b], [row.c, row.d]])
        w = ok / err
        q = np.linalg.qr(w[:, None] * b, mode="reduced")[0]

        def clean(x, w=w, q=q):
            v = w[:, None] * x
            return v - q @ (q.T @ v)

        mats.append(clean(a[:, 1:]))
        targets.append(clean(y[:, None]))
        det.append(
            (k[row.Index], p[(p * p).sum(axis=1) < 100] @ j, j, row.e_njy, clean)
        )
    q = np.linalg.qr(np.vstack(mats), mode="reduced")[0]
    y0 = np.vstack(targets)[:, 0]
    y = y0 - q @ (q.T @ y0)
    fact = max(1, chi0 / dof)

    def score(d):
        a = np.vstack(
            [clean(profiles(ps, xy, d[None, :] @ j) * s) for ps, xy, j, s, clean in det]
        )[:, 0]
        v = a - q @ (q.T @ a)
        return -((v @ y) ** 2) / (v @ v) / fact

    fit = minimize(score, np.zeros(2), method="L-BFGS-B", bounds=[(-0.95, 0.95)] * 2)
    assert fit.success
    return fit.x, -score(np.zeros(2)), score(np.zeros(2)) - fit.fun


def contrasts(results, field, mode, ids, start):
    # Differences retain common-field changes across filters. Do not subtract
    # a trend estimated on these possibly variable stars.
    z = field.pivot(index="id", columns="band", values=mode)
    u = np.array([(z["2025-" + b] - z[start + "-" + b]).values for b in FILT]).T
    ctrl = u[ids]
    cov = ctrl.T @ ctrl / len(ids)
    if mode == "flux":
        ref = [
            results["pre-" + b if b == V and start == "2005" else start + "-" + b]
            for b in FILT
        ]
        end = [results["2025-" + b] for b in FILT]
        d = np.array([q["f"][0] - p["f"][0] for q, p in zip(end, ref, strict=True)])
        s2 = np.array(
            [q["s"] ** 2 + p["s"] ** 2 for q, p in zip(end, ref, strict=True)]
        )
        cov += np.diag(np.maximum(s2 - np.diag(cov), 0))
    else:
        d = u[0] / 0.52
        cov = cov / 0.52**2
        ctrl = ctrl / 0.52
    return d, cov + 0.01 * np.outer(d, d), ctrl


def fading(results, d, cov, hot, keep_old=False):
    """Fit one remaining fraction of the 2019 light at its measured colours.

    This is a counterexample, not a confidence region. Hold the published
    contrast covariance fixed and condition on the measured reference spectra.
    """
    old = np.array([results[("pre-" if b == V else "2005-") + b]["f"][0] for b in FILT])
    baseline = np.array([results["2019-" + b]["f"][0] for b in FILT])
    fade = baseline - old if keep_old else baseline
    inv = np.linalg.inv(cov)
    fraction = np.clip(1 + (fade @ inv @ (d - hot)) / (fade @ inv @ fade), 0, 1)
    pred = hot + (fraction - 1) * fade
    return fraction, (d - pred) @ inv @ (d - pred), pred


def check_donors(results, images):
    """Add observed cores, then bracket that test with a matched model PSF."""
    from physics import bb

    frames, k, z = load()
    with np.load("scene.npz") as f:
        donor = f["donor"]
    amp = 25 * bb() / bb()[1]
    point = []
    responses = []
    for start in ("2005", "2019", "2025"):
        gains = []
        for band, scale in zip(FILT, amp, strict=True):
            name = start + "-" + band
            g = frames[frames.band == name]
            assert all(
                np.any(donor[r.offset : r.offset + r.count])
                for r in g.itertuples()
                if r.edge > 3
            )
            if start == "2025":
                # Same detector pixels and crowding, no mismatch in PSF or
                # pixel phase. Re-estimate masks and weights in the fit.
                components = design(g, k, z)
                added = [(p, a, y + scale * a[:, 0]) for p, a, y in components]
                point.append((solve(added)[0][0] - results[name]["f"][0]) / scale)
            inj = z.copy()
            inj[:, 2] += donor * scale
            newfit = solve(design(g, k, inj))[0][0]
            newap = ap(extract(g, None, inj)[0][0])
            gains.append(
                [
                    (newfit - results[name]["f"][0]) / scale,
                    (newap - ap(images[name])) / scale,
                ]
            )
        responses.append(gains)
    responses = np.array(responses)
    print(
        "Empirical throughputs by year and band, fit and aperture", responses.round(4)
    )
    np.testing.assert_allclose(
        responses[:, 1],
        [[0.8681, 0.4477], [0.7210, 0.4169], [0.7745, 0.4335]],
        atol=0.0001,
    )
    print("2025 full fitted point source, same-template diagnostic", point)
    np.testing.assert_allclose(point, [1.078, 1.039, 1.008], atol=0.001)
    return responses[-1]


def continuum(d, cov):
    """Remaining green flux after fitting an 8000 K amplitude to blue and red."""
    from physics import bb

    shape = bb(8000)[::2] / bb(8000)[1]
    w = np.linalg.solve(cov[::2, ::2], shape)
    w /= w @ shape
    contrast = np.array([-w[0], 1, -w[1]])
    return contrast @ d, np.sqrt(contrast @ cov @ contrast)


def investigate(results, images):
    from physics import bb

    field = pd.read_csv("field.csv.gz")
    assert len(field) == 204 * 15
    sel = field[
        (field.kind == "star") & (field.band == "2016-F555W") & (field.flux < 100)
    ].id.values
    # With WFC3 use the wider empirical inter-camera scatter, even when
    # the two exposures appear internally consistent.
    fluxes = field.pivot(index="id", columns="band", values="flux")
    for band in [V, I]:
        other = "2020-" + band
        q = results[other]
        single = np.hypot(q["s"], 0.1 * q["f"][0])
        for year in ("2019", "2025"):
            ref = year + "-" + band
            d = fluxes[other] - fluxes[ref]
            bright = fluxes["2016-" + band] > 100
            scatter = max(
                np.mean(d[sel] ** 2) ** 0.5, np.hypot(single, results[ref]["s"])
            )
            print(
                other,
                year,
                "20-vs-ACS, controls mean, floor, ratio",
                d[0],
                d[sel].mean(),
                scatter,
                np.nanmedian((fluxes[other] / fluxes[ref])[bright]),
            )
            assert abs(d[0]) < 3 * scatter
    response = check_donors(results, images)
    model = bb()
    color = model / model[1]
    print("20,000 K +25", color * 25, 25 / model[1])
    for start in ("2005", "2016", "2019"):
        for mode in ("flux", "ap"):
            d, cov, ctrl = contrasts(results, field, mode, sel, start)
            print(
                start,
                mode,
                "levels",
                d.round(2),
                "errors",
                np.sqrt(cov.diagonal()).round(2),
                "white",
                d.sum() / cov.sum() ** 0.5,
            )
            den = np.linalg.inv(cov)
            wt = den @ color / (color @ den @ color)
            amp = wt @ d
            sig = (wt @ cov @ wt) ** 0.5

            def score(p, d=d, den=den):
                return (d - p * color) @ den @ (d - p * color)

            print(
                "hot amp, err, floor plus 1.645 sigma, costs(0,25,best), rival tail",
                np.round(
                    [
                        amp,
                        sig,
                        max(0, amp) + 1.645 * sig,
                        score(0),
                        score(25),
                        score(max(0, amp)),
                        np.sum(ctrl @ wt <= amp - 25),
                    ],
                    4,
                ),
            )
            print(
                "blue-only sensitivity", (max(0, d[0]) + 1.645 * np.sqrt(cov[0, 0])) / color[0]
            )
            print(
                "brightening z",
                (d - 25 * color) / np.sqrt(np.diag(cov) + 0.01 * (25 * color) ** 2),
            )
            print(
                "joint counts both directions",
                np.sum(np.abs(ctrl.sum(axis=1)) >= abs(d.sum())),
                np.sum(ctrl.sum(axis=1) <= d.sum()),
            )
            if start != "2016":
                excess, error = continuum(d, cov)
                print("Green vs 8000 K on blue/red", start, mode, excess, error)
                expected = {
                    ("2005", "flux"): [17.0, 8.0],
                    ("2005", "ap"): [11.6, 10.0],
                    ("2019", "flux"): [-0.3, 8.3],
                    ("2019", "ap"): [1.0, 8.8],
                }
                np.testing.assert_allclose(
                    [excess, error], expected[start, mode], atol=0.051
                )
            if start == "2019":
                gain = response[:, 0] if mode == "flux" else response[:, 1] / 0.52
                pred = 25 * color * gain
                transferred = (d - pred) @ den @ (d - pred)
                print("Transferred 25 nJy cost", transferred)
                np.testing.assert_allclose(
                    transferred, 22.27 if mode == "flux" else 30.39, atol=0.01
                )
                if mode == "flux":
                    for keep in (False, True):
                        fraction, cost, _ = fading(results, d, cov, pred, keep)
                        print("Transferred after fading", keep, fraction, cost)
                        np.testing.assert_allclose(
                            [fraction, cost],
                            [0.096, 8.43] if keep else [0.391, 1.89],
                            atol=0.01,
                        )
                        for h in (0, 8, 25):
                            frac, cost, model_change = fading(
                                results, d, cov, h * color, keep
                            )
                            print(
                                "Residual fraction and cost",
                                keep,
                                h,
                                frac,
                                cost,
                                model_change,
                            )
                            expected = (
                                [1.45, 4.43, 16.19] if keep else [0.33, 1.19, 4.86]
                            )
                            np.testing.assert_allclose(
                                cost, expected[(0, 8, 25).index(h)], atol=0.01
                            )
                up = max(0, amp) + 1.645 * sig
                np.testing.assert_allclose(
                    [amp, sig, score(0), score(25)],
                    [-12.69, 6.46, 4.02, 34.24]
                    if mode == "flux"
                    else [-13.27, 6.06, 5.02, 40.09],
                    atol=0.02,
                )
                print(
                    "hot sensitivity, x1.5 errors and 65% transfer, stress pull",
                    up,
                    1.5 * up / 0.65,
                    (25 * 0.65 - amp) / (1.5 * sig),
                )
                print(
                    "rise chi2 by band",
                    np.round((d - 25 * color) ** 2 / np.diag(cov), 2),
                )
    for T in (8000, 20000, 50000, 65000):
        print(T, bb(T) * 1e4, 10.62 / bb(T)[1])
    for T, L0 in [(21500, 14000), (17500, 8000), (65000, 7000)]:
        print(T, L0, bb(T) * L0)
    print(
        "Galactic only, host and distance stress",
        10.62 / bb(20000, av=0.11)[1],
        10.62 / bb(20000, distance=34.4)[1],
    )
    old = results["pre-" + V]["f"][0]
    a, b, l = [results[str(yr) + "-" + V] for yr in [2016, 2019, 2025]]
    t1, t2, t3 = [(q["mjd"] - 55967.4) / 1.007125 for q in [a, b, l]]
    L = np.log((a["f"][0] - old) / (b["f"][0] - old)) / np.log(t2 / t1)
    print(
        "dates",
        t1,
        t2,
        t3,
        "PL",
        L,
        old + (b["f"][0] - old) * (t3 / t2) ** -L,
        "iron",
        old + (b["f"][0] - old) * 0.5 ** ((t3 - t2) / (365.25 * 2.74)),
    )


def stress(frames, k, z):
    # Retrospective envelopes for registration, background and relative blend geometry.
    calibrated = STARS.copy()
    calibrated[[2, 3, 4]] += [[0.10, 0.1], [-0.1, 0.15], [0.14, 0.18]]
    near = calibrated.copy()
    near[0] = [-0.145, 0.08]
    near[1] += [0.2, 0]
    variants = [
        (STARS, 10, 11, 1),
        (STARS, 7.6, 11, 1),
        (STARS, 10, 11, 0),
        (STARS, 11, 13, 1),
        (STARS, 6, 7, 1),
        (calibrated, 10, 11, 1),
        (near, 10, 11, 1),
    ]
    variants += [
        (STARS + d, 10, 11, 1) for d in [[0.10, 0], [-0.10, 0], [0, 0.10], [0, -0.10]]
    ]
    for b in FILT:
        tab = []
        for year in ("pre", "2019", "2025"):
            g = frames[
                frames.band.str.endswith(b)
                & (
                    (frames.mjd < 55000)
                    if year == "pre"
                    else frames.band.str.startswith(year)
                )
            ]
            tab.append(
                [
                    solve(design(g, k, z, stars), r, n, bg)[0][0]
                    for stars, r, n, bg in variants
                ]
            )
        y = np.array(tab)
        print(
            "sensitivity",
            b,
            np.round(y, 1),
            "ranges",
            [
                (round(t.min(), 1), round(t.max(), 1))
                for t in (y[2] - y[0], y[2] - y[1])
            ],
        )


def flexible(g, k, z):
    """Add independent x and y shape derivatives at S2-S5, with no shift prior."""
    from scene import profiles

    comp = design(g, k, z)
    blocks, chi, dof = solve(comp, detail=True)
    mats = []
    targets = []
    for row, (pos, _, _), block in zip(g.itertuples(), comp, blocks, strict=True):
        a, b, y, err, ok = block
        j = np.array([[row.a, row.b], [row.c, row.d]])
        uv = pos[(pos * pos).sum(axis=1) < 100]
        x = [a]
        for delta in 0.01 * np.eye(2):
            x.append(
                (
                    profiles(k[row.Index], uv @ j, (STARS[1:5] + delta) @ j) * row.e_njy
                    - a[:, 1:5]
                )
                / 0.01
            )
        A = np.column_stack(x)
        w = ok / err
        Q = np.linalg.qr(b * w[:, None])[0]
        mats.append(A * w[:, None] - Q @ (Q.T @ (A * w[:, None])))
        targets.append(y * w - Q @ (Q.T @ (y * w)))
    X = np.vstack(mats)
    Y = np.concatenate(targets)
    cov = np.linalg.inv(X.T @ X)
    u = cov @ X.T @ Y
    return u[0], np.sqrt(cov[0, 0] * max(1, chi / dof))


def calibration(g, k, z):
    for lab, w in g.groupby("band"):
        if lab.startswith(("2025", "2013a")) or lab in (
            "2013-F555W",
            "2016-F555W",
            "2019-F555W",
        ):
            pos, stat, delta = location(w, k, z)
            print(
                lab,
                "free offsets mas, no-source penalty, release gain",
                pos * 50,
                stat,
                delta,
                "flexible",
                flexible(w, k, z),
            )
            if lab.startswith("2013a"):
                assert np.linalg.norm(pos * 50) < 2
            if lab == "2025-F555W":
                np.testing.assert_allclose(pos * 50, [-10.5, -9.66], atol=0.1)
                np.testing.assert_allclose(
                    [stat, *flexible(w, k, z)], [92, 41.31, 5.33], atol=0.05
                )
                for key, e in w.groupby(w.f.str[:6]):
                    print(
                        key,
                        "independent visit",
                        solve(design(e, k, z))[0][0],
                        solve(design(e, k, z))[1][0],
                    )
    # Monochromatic approximation to flux zero points (SVO, Vega).
    prior = np.array(
        [
            27.622,
            28.551,
            27.221,
            27.308,
            25.918,
            28.386,
            27.942,
            28.763,
            27.470,
            29.305,
            27.329,
        ]
    )
    vega = 3662.24e9 * 10 ** (-0.4 * prior)
    pre = solve(design(g[(g.mjd < 55000) & g.band.str.endswith(V)], k, z))[0]
    print("pre green vs Extended Data 1", pre - vega)
    print("external 2019 level", 3662.24e9 * 10 ** (-0.4 * 27.055))


def old_light(r):
    """Schwab et al. Table 1. Ratios cancel per-filter Vega zero points.

    The two estimates share HST data. Do not average them or interpret
    the propagated uncertainty here as an independent measurement.
    """
    before = np.array([27.589, 27.622, 27.532])
    late = np.array([27.402, 27.055, 27.193])
    ratio = 10 ** (-0.4 * (before - late))
    anchor = np.array([r["2019-" + b]["f"][0] for b in FILT])
    old = np.array([r[("pre-" if b == V else "2005-") + b]["f"][0] for b in FILT])
    return anchor * ratio, -2.5 * np.log10(old / anchor) - (before - late)


def tests_on_report(r, t):
    external, dm = old_light(r)
    residual = r["2025-" + V]["f"][0] - external[1]
    floor = t["2005-" + V][1]
    # Bracket fixing the literature ratio and adding its published errors
    # independently. The same 2019 reference enters the calibration.
    ratio_err = external[1] * 0.4 * np.log(10) * np.hypot(.060, .060)
    bracket = residual / np.array([np.hypot(floor, ratio_err), floor])
    print("Published-ratio S1, pre-minus-2019 magnitude offsets", external, dm)
    print("Green excess against higher S1, working error units", residual, bracket)
    np.testing.assert_allclose([dm[1], dm[2], external[1], residual], [.35,.65,35.2,9.6], atol=.06)
    assert 1.2 < min(bracket) <= max(bracket) < 1.5

    np.testing.assert_allclose(
        [
            r[q + "-" + V]["f"][0]
            for q in ("pre", "2013", "2014", "2016", "2019", "2025")
        ],
        [25.67, 606.10, 134.54, 71.55, 59.44, 44.82],
        atol=0.025,
    )
    np.testing.assert_allclose(
        r["2025-" + V]["visits"], [36.20, 51.91, 49.43, 54.67, 36.86], atol=0.02
    )
    np.testing.assert_allclose(
        [r["2025-" + q]["f"][0] for q in FILT], [24.49, 44.82, 20.55], atol=0.025
    )
    np.testing.assert_allclose(
        t["2005-" + V], [19.145, 6.557, 10.753, 3.653], atol=0.01
    )
    np.testing.assert_allclose(
        t["2019-" + V], [-14.624, 8.307, -7.002, 4.794], atol=0.01
    )
    for year in ("2005", "2019"):
        d, err, h, j = t[year + "-" + V]
        assert max(abs(d / err), abs(h / j)) < 3.20


if __name__ == "__main__":
    res, images, tests = replay()
    tests_on_report(res, tests)
    investigate(res, images)
    calibration(*load())
    stress(*load())
    print(
        "PASS · 188 exposures, 28 reserved, calibrated central source. Neither green difference passes."
    )
