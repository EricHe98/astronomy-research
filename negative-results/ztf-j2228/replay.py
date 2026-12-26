"""Run all stages on public measurements and verify the tracked results."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import json
import subprocess
import sys

import numpy as np
import pandas as pd
from archive import HERE, J, ground
from astropy.timeseries import LombScargle
from clock import F, flux


def peak():
    """Cold period recovery. No frequency input or phase from the ephemeris."""
    d = ground()
    a = d[["time", "mag", "magerr", "code", "sid"]].to_numpy(float).T
    _, y, w = flux(a)
    # Screen the full interval at 4 samples per independent frequency.
    t = a[0] - a[0].mean()
    ls = LombScargle(t, y, dy=1 / w)
    freq = np.arange(24.0, 180.0, 0.25 / np.ptp(t))
    power = ls.power(freq, method="fast", assume_regular_frequency=True)
    winner = freq[power.argmax()]
    print("Largest ZTF sinusoid, minutes", 1440 / winner, flush=True)
    assert abs(winner - 2 * F) * np.ptp(t) < 0.5


def compare_tables():
    for name in ("profiles", "prediction", "models", "scores"):
        old = pd.read_csv(HERE / (name + ".csv"))
        new = pd.read_csv(J / (name + ".csv"))
        # Allow round-off and the finite precision of nonlinear optimization.
        pd.testing.assert_frame_equal(old, new, check_exact=False, atol=0.004, rtol=2e-5)
    ref = json.loads((HERE / "physical.json").read_text())
    fresh = json.loads((J / "physical.json").read_text())

    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                check(a[k], b[k])
        elif isinstance(a, list):
            for r, s in zip(a, b, strict=True):
                check(r, s)
        else:
            np.testing.assert_allclose(a, b, rtol=1e-6, atol=1e-9)

    check(ref, fresh)
    assert (J / "timing.png").read_bytes().startswith(b"\x89PNG")
    print("Tables, physical calculation and figure generation checked.", flush=True)


def report_tests(root=J):
    d = pd.read_csv(root / "prediction.csv")
    g = d[(d.archive == "Gaia") & (d["sample"] == "early")]
    p = d[d.archive == "PS1"]
    assert set(g.qa) == {"strict", "inclusive", "equal", "corrected"}
    assert set(p.qa) == {"strict", "inclusive"}
    assert (g.groups >= 12).all() and (g.z >= 3).all()
    assert (g.vs_constant >= 9).all() and (g.min_year > 0).all()
    passes = (p.groups >= 12) & (p.z >= 3) & (p.vs_constant >= 9) & (p.vs_break >= 9)
    # A reproducible failed check is part of the result. Keep the original gates.
    assert dict(zip(p.qa, passes, strict=True)) == {"strict": False, "inclusive": True}
    strict = p[p.qa == "strict"].iloc[0]
    assert strict.z < 3 and strict.vs_constant < 9 and strict.vs_break < 9
    print("Early Gaia passes. Pan-STARRS fails the prespecified test.")
    a = pd.read_csv(root / "profiles.csv").set_index("name")
    assert 0 < a.loc["free bands", "rate"] < a.loc["ZTF depth>20.1", "rate"]
    assert a.loc["h4", "rate"] < 0  # Preserve a discordant result.


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so validation is enabled.")
    if sys.argv[1:] == ["--offline"]:
        from figure import run
        report_tests(HERE)
        pred = pd.read_csv(HERE / "prediction.csv")
        strict = pred.query("qa == 'strict' and sample == 'early' and archive == 'Gaia'")
        assert round(strict.vs_constant.item(), 2) == 32.86
        assert round(pred.query("qa == 'strict' and archive == 'PS1'").z.item(), 2) == 2.60
        scores = pd.read_csv(HERE / "scores.csv")
        assert scores.groupby("noise").model.nunique().to_dict() == {1.: 8, 1.4: 8}
        assert scores.ess.min() > 0
        run(offline=True)
        print("Frozen forecast, both gates, eight seasons and plot checked without archives.")
        sys.exit(0)
    if len(sys.argv) == 1:
        peak()
        for step in ("clock", "predict", "profiles", "compare", "physical", "figure"):
            print("Running", step, flush=True)
            subprocess.run([sys.executable, str(HERE / (step + ".py"))], check=True)
    elif sys.argv[1:] == ["peak"]:
        peak()
        sys.exit(0)
    elif sys.argv[1:] != ["check"]:
        raise ValueError("Expected --offline, no option, peak or check")
    report_tests()
    compare_tables()
