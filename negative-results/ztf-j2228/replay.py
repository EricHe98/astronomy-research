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


def seasonal_audit(root):
    """Test a changepoint against smooth curvature in the eight plotted seasons."""
    from clock import MID

    rows = json.loads((root / "timing.json").read_text())["seasons"]
    assert len(rows) == 8 and sum(r["count"] for r in rows) == 3471
    t = np.array([r["day"] - MID for r in rows]) / 365.25
    y = np.array([r["oc_s"] for r in rows])
    s = np.array([max(r["jack_s"], r["formal_s"]) for r in rows])
    assert np.all(np.diff(t) > 0)

    def fit(use, x):
        a = x[use] / s[use, None]
        b = np.linalg.lstsq(a, y[use] / s[use], rcond=None)[0]
        return np.sum(((y[use] - x[use] @ b) / s[use])**2), x @ b, b

    def compare(use):
        # Fit epoch and slope afresh. Search only the retained times for a
        # hinge, with at least two seasons on each side including the knot.
        p = np.c_[np.ones(len(t)), t]
        grid = np.linspace(t[use][1], t[use][-2], 1001)
        broken = min(
            (fit(use, np.c_[p, np.maximum(t - cut, 0)]) for cut in grid),
            key=lambda q: q[0],
        )
        return fit(use, p), fit(use, np.c_[p, t*t]), broken

    full = compare(np.ones(len(t), bool))
    cv = [compare(np.arange(len(t)) != i) for i in range(len(t))]
    factor = 2 * (86400 / F) / (365.25 * 86400)**2 * 1e12
    rates = np.array([q[1][2][-1] * factor for q in [full] + cv])
    print("Seasonal rate, then one omitted (1e-12 s/s)", rates)
    np.testing.assert_allclose([rates[0], min(rates), max(rates)], [19.396, 17.426, 22.024], atol=.001)
    rms = []
    for j, (loss, _, _) in enumerate(full):
        held = np.array([c[j][1][i] for i, c in enumerate(cv)])
        rms.append(np.sqrt(np.mean((y-held)**2)))
        print(("steady", "smooth", "one break")[j], "season loss and omitted RMS (s)", loss, rms[-1])
    np.testing.assert_allclose(rms, [33.724, 10.935, 10.907], atol=.001)


def physical_audit():
    from physical import scales, trough
    from clock import MID, lock

    model = lock()
    p = json.loads((HERE / "physical.json").read_text())
    fresh = scales(HERE)
    for k, v in fresh.items():
        if k != "mass_examples":
            np.testing.assert_allclose(p[k], v, rtol=1e-6)
    for old, new in zip(p["mass_examples"], fresh["mass_examples"], strict=True):
        for k, v in new.items():
            np.testing.assert_allclose(old[k], v, rtol=1e-6)
    for key, band in (("zero_s", "clean"), ("green_s", "g"), ("red_s", "r")):
        np.testing.assert_allclose(trough(model[band+"_quadratic"]), p[key], atol=.001)
    np.testing.assert_allclose(2459000.5 + MID + p["zero_s"]/86400, p["bjd"], atol=1e-8, rtol=0)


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
        seasonal_audit(HERE)
        physical_audit()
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
            options = ["--archive"] if step == "figure" else []
            subprocess.run([sys.executable, str(HERE / (step + ".py")), *options], check=True)
    elif sys.argv[1:] == ["peak"]:
        peak()
        sys.exit(0)
    elif sys.argv[1:] != ["check"]:
        raise ValueError("Expected --offline, no option, peak or check")
    report_tests()
    compare_tables()
