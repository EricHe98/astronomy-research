from calibrate import ROOT, YEAR, REF, xy
import pandas as pd, numpy as np


def prepare():
    from obtain import data, TARGET, vector

    s = data([TARGET], "EPOCH_SPECTRUM_RVS").set_index("transit_id")
    w = pd.read_csv(ROOT / "spectra.csv.gz", dtype={"transit_id": str})
    s = s.loc[w.transit_id]
    f = np.stack(s.flux.map(vector))
    e = np.stack(s.flux_error.map(vector))
    print(
        s.is_contaminated.sum(), s.combined_ccds.value_counts(), s.deblended_ccds.sum()
    )
    assert f.shape == (23, 961) and np.allclose(
        s.obs_time_rv + 55197, w.mjd, rtol=0, atol=0.001
    )
    return f, e, w


def single(f):
    from scipy.optimize import minimize_scalar

    # Cross-correlate against the other velocities, once per transit.
    df = []
    wave = 846 + 0.025 * np.arange(961)
    for i, s in enumerate(f):
        j = np.arange(len(f)) != i
        t = np.nanmedian(f[j][:, 12:-12], axis=0)
        z = wave[12:-12]
        use = (np.isfinite(s[12:-12] + t)) & (t < 1.07)

        def cost(u):
            p = np.interp(z / (1.0 + u / 299792.458), z, t)
            m = use & np.isfinite(p) & (z > 846.6) & (z < 869.4)
            x = np.c_[np.ones(len(z)), z - 858, p]
            r = s[12:-12][m] - x[m] @ np.linalg.lstsq(x[m], s[12:-12][m], rcond=None)[0]
            return np.mean(r * r)

        u = minimize_scalar(cost, bounds=(-22, 22), method="bounded")
        df.append([u.x, 100 * np.sqrt(u.fun)])
    return np.array(df)


def double(t, ref=57936.375):
    e = 0.7366525451882862
    p = 6.395659594937387
    w = np.radians(128.03113)
    per = ref - 0.331224134355949
    a = xy(t, p, e, (REF - per) / p * (2 * np.pi))
    z = np.cos(np.arctan2(a[:, 1], a[:, 0]) + w) + e * np.cos(w)
    return np.column_stack([-32.64179 + 31.87651 * z, -32.64179 - 36.775415 * z])


def trial(f, v):
    from scipy.optimize import least_squares

    pred = double(v.mjd.values)
    wave = 846 + 0.025 * np.arange(961)
    x = wave[10:-10]
    import warnings

    ans = []
    for i, row in enumerate(f):
        # Stellar profile near conjunction inferred only from visits with a
        # single published peak. Compare every transit, omit itself.
        use = v.va.isna().to_numpy(copy=True)
        use[i] = False
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            tpl = np.nanmedian(f[use, 10:-10], axis=0)
        s = row[10:-10]
        m = np.isfinite(tpl + s) & (x > 846.65) & (x < 869.4)
        for rest in [850.035, 854.444, 866.452]:
            m &= abs(x - rest) > 0.7
        tpl = np.interp(x, x[np.isfinite(tpl)], tpl[np.isfinite(tpl)])
        wl = x[m]

        def res(p):
            v0, delta = p

            def shift(dv):
                return np.interp(wl / (1 + (dv + v0) / 299792.458), x, tpl)

            line = (shift(-delta / 2) + shift(delta / 2)) / 2
            A = np.c_[np.ones(len(wl)), wl - 858, line]
            return s[m] - A @ np.linalg.lstsq(A, s[m], rcond=None)[0]

        fits = [
            least_squares(res, [0, u], bounds=([-28, 0], [28, 95]))
            for u in [3.0, 30.0, 60.0]
        ]
        t = min(fits, key=lambda r: r.cost)
        ans.append(
            [
                i,
                t.x[0],
                t.x[1],
                abs(pred[i, 0] - pred[i, 1]),
                np.sqrt(np.mean(t.fun**2)),
                np.sqrt(np.mean(res([t.x[0], 0]) ** 2)),
            ]
        )
    return np.asarray(ans)


def periods(t, z):
    from astropy.timeseries import LombScargle

    ls = LombScargle(t, z**2)
    f = np.arange(1 / 200.0, 2.2, 0.000025)
    score = ls.power(f, method="fast", assume_regular_frequency=True)
    k = np.where((score[1:-1] > score[:-2]) & (score[1:-1] > score[2:]))[0] + 1
    rows = []
    for j in k[np.argsort(-score[k])]:
        if any(abs(f[j] - x[0]) < 0.0005 for x in rows):
            continue
        ph = 2 * np.pi * f[j] * (t - REF)
        a, b, c = np.linalg.lstsq(
            np.c_[np.ones(len(t)), np.cos(ph), np.sin(ph)], z**2, rcond=None
        )[0]
        maximum = REF + np.arctan2(c, b) / (2 * np.pi * f[j])
        predicted = np.sqrt(
            np.maximum(a + np.hypot(b, c) * np.cos(2 * np.pi * f[j] * (t - maximum)), 0)
        )
        rows.append(
            [
                f[j],
                2 / f[j],
                score[j],
                a,
                np.hypot(b, c),
                maximum,
                np.std(z - predicted),
            ]
        )
        if len(rows) == 10:
            break
    return np.array(rows)


def line(t, p):
    P, e, T, w, K = p
    a = xy(t, P, e, -2 * np.pi * T)
    return K * (np.cos(np.arctan2(a[:, 1], a[:, 0]) + w) + e * np.cos(w))


def fits(t, y):
    from scipy.optimize import least_squares

    m = periods(t, y)
    # T = phase of periastron in cycles from reference.
    g = np.array(
        [
            6.39565959494,
            0.736652545,
            ((57936.375 - 0.331224 - REF) / 6.39565959494 + 0.5) % 1 - 0.5,
            np.radians(128.03113),
            68.651924,
        ]
    )

    def res(p):
        return abs(line(t, p)) - y

    out = []
    for fr, P, score, a, b, tm, r in m:
        seeds = [
            np.array([P, 0.20, (tm - REF) / P + w / 2 / np.pi, w, 40.0])
            for w in np.linspace(-np.pi, np.pi, 9)[:-1]
        ]
        sols = []
        for s in seeds:
            fit = least_squares(
                res,
                s,
                bounds=(
                    [P - 0.0004 * P**2, 0, -2, -10, 10],
                    [P + 0.0004 * P**2, 0.85, 2, 10, 160],
                ),
                x_scale="jac",
                max_nfev=200,
            )
            sols.append((fit.cost * 2, fit.x))
        out.append(min(sols, key=lambda a: a[0]))
    j = least_squares(
        res,
        g,
        bounds=([6.38, 0.0, -1, -10, 10], [6.415, 0.9, 1, 10, 160]),
        x_scale="jac",
    )
    out.extend([(2 * j.cost, j.x), (res(g) @ res(g), g)])
    return sorted(out, key=lambda a: a[0])


FROZEN = np.array(
    [
        [16.804489, 0.276672, -0.119905, 0.664822, 35.830686],
        [
            6.395659594937387,
            0.7366525451882862,
            ((57936.375 - 0.331224134355949 - REF) / 6.395659594937387 + 0.5) % 1 - 0.5,
            np.radians(128.03113048046603),
            68.651924,
        ],
        [6.394746, 0.663736, 0.458334, 2.149443, 65.826777],
        [18.183146, 0.393544, 0.058313, -0.807498, 45.099934],
    ]
)
