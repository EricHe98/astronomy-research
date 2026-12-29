"""Sensitivity analysis with real stellar scans and variable artificial obstructions."""

import numpy as np
from shape import runs, P, mtf
from tests import gate, test


def shifted(px, slide):
    # Cross-scan sum. Pad to suppress wraparound, displace a copy of each observed
    # reference profile by a continuous AL distance at its measured plate scale.
    a = np.pad(px, ((0, 0), (12, 12)))
    q = np.fft.rfftfreq(a.shape[1])
    return np.fft.irfft(
        np.fft.rfft(a) * np.exp(-2j * np.pi * slide[:, None] * q), axis=-1
    )[:, 12:-12]


def plant(z, x, pa, rho, asym):
    z = z[z.sid == x.sid.iloc[0]]
    p = z[P].to_numpy()
    slide = rho * np.cos(np.deg2rad(z.pa.values - pa)) / z.width.values
    alt = asym * shifted(p, slide) + (1 - asym) * shifted(p, -slide)
    order = x.index.get_indexer(z.scan)
    assert min(order) >= 0
    return z.model.values, p, alt, order


def score(sc, z, ids, reps=4):
    rng = np.random.default_rng(225543)
    results = []
    for sid in ids:
        x = sc[sc.sid == sid].copy()
        g = runs(x)
        for n in range(reps):
            # One visit in three dims. All visits in a day group share the same state.
            fade = rng.random(g[-1] + 1) < 0.33
            dm = (fade * rng.uniform(0.4, 2.3, len(fade)))[g]
            x["mag"] = np.median(x.mag) + dm
            pa = float(rng.uniform(0, 180))
            radius = [75, 125, 175, 250][n % 4]
            asym = rng.uniform(0.5, 0.9)
            model, p, alt, idx = plant(z, x, pa, radius, asym)
            for frac in [0, 0.003, 0.01, 0.02, 0.05]:
                light = frac * 10 ** (0.4 * dm[idx])
                y = (1 - light[:, None]) * p + light[:, None] * alt
                y -= np.median(y[:, [0, 1, 16, 17]], axis=1)[:, None]
                dy = mtf(y) - model
                x["res"] = [np.median(dy[idx == i]) for i in range(len(x))]
                try:
                    fits = test(x, pa, 4096)
                    passed = gate(fits, pa)
                    v = fits[-1]
                    results.append(
                        [
                            sid,
                            radius,
                            n,
                            frac,
                            passed,
                            v["z"],
                            v["b"],
                            v["p"],
                            v["neff"],
                        ]
                    )
                except ValueError:
                    results.append(
                        [sid, radius, n, frac, False, np.nan, np.nan, np.nan, np.nan]
                    )
    import pandas as pd

    return pd.DataFrame(results, columns="sid mas trial flux pass z b p neff".split())
