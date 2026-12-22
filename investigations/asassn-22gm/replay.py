"""Run the focused analysis from scratch or from a local cache and check the claims."""

import os
import subprocess
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
ENV = dict(
    os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", MPLBACKEND="Agg"
)


def verify():
    import json
    from io import StringIO

    import numpy as np
    import pandas as pd

    from calibration import TEST
    from geometry import P, area, curve
    from neighbour import neighbor
    from odds import evidence
    from rivals import load_data
    from timing import CACHE, prediction
    from validation import joined, statistics

    panel = pd.read_csv(StringIO(TEST), dtype=str)
    blinded = pd.read_csv(CACHE / "replay.csv", dtype={"tag": str})
    t = blinded.merge(panel, validate="1:1")
    assert (
        len(t) == 50
        and t[t.name.notna()].trigger.sum() == 5
        and t[t.name.isna()].trigger.sum() == 1
    )
    d = pd.read_csv(CACHE / "control_draws.csv")
    assert d.groupby("low").flag.sum().tolist() == [29, 33, 24, 21]
    m = json.loads((CACHE / "forecast.json").read_text())
    assert m["n"] == [0, 1668, 37297, 51533]
    assert abs(m["period"] - 2488.464605) < 0.00001
    for exp in (4.42, 200, 600, 1800):
        t = np.linspace(-P / 2, P / 2, 5001)
        z = prediction(t + m["t0"], exp, m)
        np.testing.assert_allclose(np.trapezoid(z, t), m["width"] * m["depth"], rtol=2.0e-6)
    np.testing.assert_allclose(area(np.array([0.0, 1.0, 3.0]), 1.0, 2.0), [np.pi, np.pi, 0.0])
    test = curve(np.array([-100.0, 0.0, 100.0]), 0.025, 0.15, 0.10, 0.93, 0.35)
    np.testing.assert_allclose(test, [1.0, 0.07, 1.0], atol=1.0e-7)
    a = pd.read_csv(CACHE / "rivals.csv")
    assert a.loc[a.contradictions == 0, "count"].tolist() == [51533]
    v = load_data()
    q = statistics(joined(v), "sector")
    assert (
        q["n"] == 36656 and q["z"] > 5 and sum(statistics(val)["z"] > 2 for val in v.values()) >= 2
    )
    assert evidence(v, m, 0) > 20
    h = pd.read_csv(CACHE / "harmonics.csv").iloc[0]
    assert h.value / h.err > 5
    alt = pd.read_csv(CACHE / "offsets.csv")
    assert alt.loc[alt.clock == "VSX", "z"].max() < 3
    neighbors = neighbor()
    assert np.nanmin(neighbors[:, 1]) > 0.90
    f = pd.read_csv(CACHE / "skeptical.csv")
    assert f.success.all() and f[np.isclose(f.ratio, 1.0)].dc.min() > 12
    a = pd.read_csv(CACHE / "auxiliary.csv").query("use and k == 6")
    assert len(a) == 13
    assert a[a.band == "sm"].pull.abs().max() < 2
    assert a[a.band == "bp"].pull.max() > 5
    var = pd.read_csv(CACHE / "variable.csv")
    assert var[var.ratio == 1].dc.item() > 12
    spectra = json.loads((CACHE / "boss" / "spectrum.json").read_text())
    for day, count, score in [("60558", 464, 14.94), ("60557", 468, 9.38)]:
        d = spectra[day]
        assert d["nominal"]["count"] == 4 and abs(d["nominal"]["score"] - score) < 0.01
        assert not d["mask"]["usable"] and d["arms"]["score"] > 9
        assert all(d[name]["passed"] for name in ("narrower", "wider", "sky", "quadratic"))
        assert sum(c["usable"] for c in d["controls"]) == count
        assert not any(c["passed"] for c in d["controls"])
        assert 0.10 < d["phase"][0] < d["phase"][2] < 0.49
    assert all(h["max_joint_sn"] < 2 for h in spectra["balmer"].values())
    assert spectra["models"]["skeptical"]["single_core"] > 0.80
    print("Verified both nights, field controls, camera masks and the competing absorption fit.")
    print(
        "Verified panel, exposure integration, clock, location control, competing fits and prediction."
    )


if __name__ == "__main__":
    if "--verify-only" not in sys.argv:
        for module in (
            "calibration",
            "timing",
            "cutouts",
            "optics",
            "validation",
            "rivals",
            "location",
            "neighbour",
            "geometry",
            "odds",
            "physical",
            "spectrum",
            "figure",
        ):
            print("Running", module, flush=True)
            subprocess.run([sys.executable, str(SCRIPTS / (module + ".py"))], env=ENV, check=True)
    verify()
