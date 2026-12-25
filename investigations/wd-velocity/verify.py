"""Independent checks of the frequency profiler and integration resolution."""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from archive import P, S
from orbits import scan
from scipy.optimize import minimize_scalar
from smear import compare
from timing import band
from velocities import read

rng = np.random.default_rng(20261225)
diff = []
for trial in range(20):
    n = rng.integers(3, 14)
    t = np.cumsum(rng.uniform(942, 1220, n))
    s = rng.uniform(870, 900, n)
    e = rng.uniform(18, 80, n)
    v = rng.normal(0, 320, n)
    periods = np.array([19.32, 35.0, 59.0, 61.0, 98.0, 320.0])
    a, k = band(t, s, v, e, periods)
    for j, p in enumerate(periods):
        limit = (2 * np.pi * 1.3271244e11 * 1.44 / (60 * p)) ** (1 / 3)
        yc = (v - np.average(v, weights=e**-2)) / e

        def mod(phi):
            x = np.sinc(s / (60 * p)) * np.sin(
                2 * np.pi * (t - t[0]) / (60 * p) + np.asarray(phi)[..., None]
            )
            xc = (x - np.average(x, axis=-1, weights=e**-2)[..., None]) / e
            amp = np.clip((xc @ yc) / (xc**2).sum(-1), -limit, limit)
            return np.sum((yc - amp[..., None] * xc) ** 2, axis=-1)

        angles = np.linspace(0, np.pi, 600, endpoint=False)
        cost = mod(angles)
        b = min(
            minimize_scalar(
                mod, bounds=[x - 0.006, x + 0.006], method="bounded", options={"xatol": 1e-12}
            ).fun
            for x in angles[(cost <= np.roll(cost, 1)) & (cost <= np.roll(cost, -1))]
        )
        diff.append(a[j] - b)
assert len(diff) == 120 and max(abs(np.asarray(diff))) < 3.0e-5
print("Largest difference in chi-square across 120 direct phase checks", max(abs(np.asarray(diff))))

df = pd.read_csv(P / "broadening.csv")
dev = []
for _, row in df[df.smear].iterrows():
    fit = compare(read(S / row.file), row.period, True, steps=41)
    dev.append((abs(row.chi - fit["chi"]), abs(row.K - fit["K"])))
assert np.max(dev, axis=0)[0] < 0.01
print("Maximum changes in chi-square and K for 41 integration nodes", np.max(dev, axis=0))


def verify_orbit():
    """Replay the committed comparison, integrating velocities by antiderivative."""
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf8"))["J0831"]
    obs = pd.DataFrame(data["nominal_data"])
    assert (len(obs), obs.site.eq("APO").sum()) == (19, 6)
    for name in ["best", "rounded_paper", "best_short"]:
        z = data["fits"][name]
        a, b, apo, kitt = z["coef"]
        phase = 2 * np.pi * 1440 * (obs.t.to_numpy() - 59276) / z["P"]
        half = obs.s.to_numpy() * np.pi / (60 * z["P"])

        def primitive(theta):
            return a * np.sin(theta) - b * np.cos(theta)

        pred = (primitive(phase + half) - primitive(phase - half)) / (2 * half) + np.where(
            obs.site == "APO", apo, kitt
        )
        np.testing.assert_allclose(pred, z["model"], rtol=0, atol=1.0e-6)
        assert abs((((pred - obs.v) / obs.e) ** 2).sum() - z["chi2"]) < 1.0e-6
    groups, flat = scan(obs, 32)
    assert abs(flat - 405.51165) < 0.001
    assert abs(groups[0][0][1] - 80.31336) < 0.001
    assert abs(groups[1][0][0] - 85.679271) < 0.00001
    assert abs(groups[1][0][1] - 6.27771) < 0.001
    assert len(data["night_removals"]) == 8
    assert all(
        abs(n["(60, 360)"][0][0] - 85.67927) < 0.001 for n in data["night_removals"].values()
    )
    ss = obs.query("site=='APO'")
    pred = data["DESI_to_Sloan"][0]["pred"]
    assert (np.abs((ss.v - pred) / ss.e) < 1).all()
    print("J0831 velocity integral, independent refit, deletions and forecast passed")


if "--orbit" in sys.argv:
    verify_orbit()
