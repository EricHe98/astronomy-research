"""Retained design tests and multi-day noise calibration for KOI-54."""

import numpy as np

from measure import DIF, F, P, fit, metrics, se, subtract, wave, wrap

SETS = [(0, 3), (3, 5), (5, 7), (7, 9), (9, 11), (11, 13), (13, 15), (15, 18)]
ANCHOR = 591.4
BASE = 0.02620


def forecasts(t):
    return np.array([BASE, BASE + DIF * (t - ANCHOR), 0.0094269668 + 2.8938132e-5 * t])


def simulation(d, kres, M=128):
    # Fit an arbitrary initial phase on exact-harmonic or freely slipping tides.
    # Residuals are sign-randomized in blocks. The first epoch is a real Kepler
    # trace with off-grid modes. Use it at the TESS dates with random offsets.
    est, t, g, x, _y, _c, r, ok, dt = fit(d, details=True)
    rng = np.random.default_rng(38118 + int(g[0]))
    labels = np.unique(
        np.column_stack([g, np.floor((t - t[0]) / 5)]), axis=0, return_inverse=True
    )[1]
    proj = np.linalg.pinv(x[ok])[:4]
    tK, resK = kres
    p0, p1 = forecasts(t[ok].mean())[:2]
    # Correlated background at the observed times, plus extra Kepler variability.
    amp = est[:2]
    jumps = rng.uniform(tK.min(), tK.max() - np.ptp(t), M)
    extra_trace = np.stack(
        [np.interp(t - t.min() + j, tK, resK) for j in jumps], axis=1
    )
    noise = (
        r[:, None] * rng.choice([-1.0, 1.0], (labels.max() + 1, M))[labels]
        + extra_trace
    )
    noise = subtract(t, g, noise)
    # Left inverse on the same joint sine/cosine and nuisance model.
    noisefit = (proj @ noise[ok]).T
    phase = rng.uniform(-0.5, 0.5, M)
    out = []
    for case, slip in enumerate([0.0, DIF]):
        arg = phase[:, None] + np.array([0.0, BASE - slip * ANCHOR])
        z = amp[None, :] * np.exp(2j * np.pi * arg)
        design = wave(t, dt, F + [0.0, slip])
        signal = subtract(t, g, design)
        trial = noisefit + (
            np.stack([z.real, z.imag], -1).reshape(M, 4) @ (proj @ signal[ok]).T
        )
        recovered = np.array([metrics(b) for b in trial])
        diff = recovered[:, 4]
        prefer = abs(wrap(diff - p1)) < abs(wrap(diff - p0))
        # Secondary check. Keep A90, impose the Kepler amplitude ratio.
        z[:, 1] *= 0.77211 / est[5]
        null = noisefit + (
            np.stack([z.real, z.imag], -1).reshape(M, 4) @ (proj @ signal[ok]).T
        )
        ratios = np.array([metrics(b)[5] for b in null])
        out.append(
            [
                int(prefer.sum()),
                np.mean(wrap(diff - [p0, p1][case])),
                np.sqrt(np.mean(wrap(diff - [p0, p1][case]) ** 2)),
                *np.std(recovered[:, [0, 1, 5]], axis=0),
                np.median(ratios),
                np.sum(ratios <= est[5]),
            ]
        )
    return np.array(out)


def alternatives(d):
    est = fit(d)
    out = []
    for kw in [
        {"raw": True},
        {"cut": 0.06},
        {"cut": 0.10},
        {"chunk": 3.0},
        {"chunk": 8.0},
        {"deg": 3},
        {"extra": []},
        *[
            {"period": p, "f": np.array([90.0, 91.0]) / p}
            for p in (P - 0.0003, P + 0.0003)
        ],
    ]:
        a = fit(d, **kw)
        a[2:5] = est[2:5] + wrap(a[2:5] - est[2:5])
        out.append(a)
    return np.array(out)


def batches(data):
    from obtain import TSETS

    for a, b in SETS:
        yield f"K{a}-{b - 1}", np.vstack([data[f"K{i}"] for i in range(a, b)])
    for group in TSETS:
        yield "T" + "-".join(map(str, group)), np.vstack([data[f"T{i}"] for i in group])


def summary(data):
    from physical import offgrid

    k = np.vstack([data[f"K{i}"] for i in range(18)])
    _, kt, _, _, _, _, kr, ok, _ = fit(k, details=True)
    kres = kt[ok], kr[ok]
    for key, d in batches(data):
        tess = key[0] == "T"
        est, valid_t, *_, accepted, _dt = fit(d, details=True)
        full = alternatives(d)
        sensitivity = abs(full - est).max(0)
        stat = np.max(
            [se(d, days=k) for k in ((3, 5, 7) if tess else (7, 14, 21))], axis=0
        )
        parts = (
            np.array([fit(d[d[:, 4] != s]) for s in np.unique(d[:, 4])])
            if len(np.unique(d[:, 4])) > 1
            else est[None, :]
        )
        miss = parts - est
        miss[:, 2:5] = wrap(miss[:, 2:5])
        omit = abs(miss).max(0)
        err = np.maximum.reduce([stat, sensitivity, omit])
        misc = {}
        if tess:
            sim = simulation(d, kres)
            blank = offgrid(d)
            misc = {
                "null_pref": int(sim[0, 0]),
                "drift_pref": int(sim[1, 0]),
                "phase_rms": sim[:, 2].max(),
                "ratio_rms": sim[:, 5].max(),
                "ratio_recovered_min": sim[:, 6].min(),
                "ratio_lower": int(sim[:, 7].sum()),
                "control_max": blank.max(),
            }
            err[4] = max(err[4], 0.016, sim[:, 2].max())
            err[5] = max(err[5], sim[:, 5].max())
            err[:2] = np.maximum(err[:2], sim[:, 3:5].max(0))
        else:
            err[4:] = np.maximum(err[4:], [0.002, 0.008])
        yield dict(
            window=key,
            t=d[:, 0].mean(),
            n=len(d),
            outside_pulse=len(valid_t),
            fitted=int(accepted.sum()),
            A90=est[0],
            e90=err[0],
            A91=est[1],
            e91=err[1],
            phase90=est[2],
            phase91=est[3],
            beat=est[4],
            e_phase=err[4],
            ratio=est[5],
            e_ratio=err[5],
            opposition=abs(1 - est[5]) / (1 + est[5]),
            sap_beat=full[0, 4],
            sap_ratio=full[0, 5],
            min_phase=full[:, 4].min(),
            max_phase=full[:, 4].max(),
            min_ratio=full[:, 5].min(),
            max_ratio=full[:, 5].max(),
            block_phase=stat[4],
            block_ratio=stat[5],
            omit_phase=omit[4],
            omit_ratio=omit[5],
            constant=BASE,
            literal=forecasts(d[:, 0].mean())[1],
            trend=forecasts(d[:, 0].mean())[2],
            **misc,
        )
