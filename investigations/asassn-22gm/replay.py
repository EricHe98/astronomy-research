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
    from geometry import area, curve
    from neighbour import neighbor
    from clock_scores import compare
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
    P = m["period"]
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
    assert compare(v, m)["fixed"][0]["gain"] > 100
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
    assert spectra["models"]["held_out_delta_chi2"]["single_core"] > 100
    print("Verified both nights, field controls, camera masks and the competing absorption fit.")
    print(
        "Verified panel, exposure integration, clock, location control, competing fits and prediction."
    )


LEDGER = SCRIPTS / "evidence.json"


def export():
    """Reduce the cached measurements to the plotted samples and test statistics."""
    import json
    import numpy as np
    import pandas as pd
    from clock_scores import compare
    from figure import bins
    from geometry import dataset
    from neighbour import neighbor
    from rivals import load_data
    from timing import CACHE, load_forecast

    series = load_data()
    sector = {}
    for k, a in series.items():
        x, y = a["X"] / a["e"], a["y"] / a["e"]
        sector[str(k)] = dict(n=len(x), xx=x@x, xy=x@y)
    g = pd.read_csv(CACHE / "geometric.csv")
    g = g[(g.limb == 0.35) & (g.floor == 0.03) & (g.omit == -1) & ~g.offset]
    aux = pd.read_csv(CACHE / "auxiliary.csv").query("k == 6 and use")
    companion = neighbor()
    # Preserve gaps in the neighbouring star's detector sequence as null.
    clean = np.where(np.isfinite(companion), companion.astype(object), None)
    spectra = json.loads((CACHE / "boss" / "spectrum.json").read_text())
    for date in ("60557", "60558"):
        rows = spectra[date].pop("controls")
        spectra[date]["field"] = dict(total=len(rows), usable=sum(x["usable"] for x in rows),
                                     passed=sum(x["passed"] for x in rows))
    data = dict(clock=load_forecast(), sectors=sector, trials=compare(series),
                af=dataset(), neighbor=clean, geometry=g.to_dict("records"),
                auxiliary=aux.to_dict("records"), binned=bins().to_dict("records"),
                spectra=spectra)
    LEDGER.write_text(json.dumps(data, default=lambda a: a.tolist(), allow_nan=False,
                                 indent=2)+"\n", encoding="utf-8", newline="\n")


def colors(data):
    """Recompute the shadow costs and challenge their predictions at other detectors."""
    import numpy as np
    from geometry import curve

    t, y, e, _ = np.asarray(data["af"])
    rows = data["auxiliary"]
    grid = data["geometry"]
    period = data["clock"]["period"]
    assert len(rows) == 13 and all(r["use"] for r in rows)

    def model(r, x, duration=4.42, frac=None):
        return curve(x-r["shift"], r["r1"], r["r2"], r["b"],
                     r["frac"] if frac is None else frac, r["limb"], duration,
                     period=period)

    scores, costs = [], []
    for r in grid:
        res = (y-model(r, t))/np.hypot(e, r["floor"])
        costs.append(2.5*np.log1p(res**2/4).sum())
        band = []
        for name in ("sm", "rp", "bp"):
            m = [a for a in rows if a["band"] == name]
            x, z, se = np.array([[a["dt"], a["y"], a["err"]] for a in m]).T
            pred = model(r, x, 2.85 if name == "sm" else 4.42)
            if np.isclose(r["ratio"], 6):
                np.testing.assert_allclose(pred, [a["pred"] for a in m], atol=1e-6)
            band.append(np.sum(((z-pred)/se)**2))
        scores.append(band)
    np.testing.assert_allclose(costs, [r["cost"] for r in grid], atol=1e-6)
    ratio = np.array([r["ratio"] for r in grid])
    i, j = [np.flatnonzero(np.isclose(ratio, k)).item() for k in (1, 6)]
    vals = np.array(scores)
    print("AF cost for equal and sixfold shadow", costs[i], costs[j])
    print("Sky Mapper, red and blue forecast costs", vals[[i, j]])
    print("minimum total auxiliary cost and ratio", vals.sum(1).min(), ratio[vals.sum(1).argmin()])
    np.testing.assert_allclose([costs[i], costs[j]], [71.021, 20.433], atol=.001)
    np.testing.assert_allclose(vals[[i, j]], [[38.8,12.4,23.4], [3.4,2.9,52.9]], atol=.055)
    assert np.isclose(ratio[vals.sum(1).argmin()], 1.5)

    # Give the sixfold geometry its own blue clock and eclipsed-light fraction.
    # Do not use the blue values to refit the primary clock or to exclude points.
    shift = np.arange(-1000, 1001)/10
    bp = [a for a in rows if a["band"] == "bp"]
    x, z, se = np.array([[a["dt"], a["y"], a["err"]] for a in bp]).T
    unit = 1-model(grid[j], (x[None, :]-shift[:, None]).ravel(), frac=1.).reshape(-1, len(x))
    for omit in (False, True):
        keep = np.ones(len(x), dtype=bool)
        if omit:
            keep[np.argmax(abs(z-model(grid[j], x))/se)] = False
        w, flux = unit[:, keep]/se[keep], (1-z[keep])/se[keep]
        beta = np.clip(w@flux/np.maximum(1e-12, (w*w).sum(1)), 0, 1)
        cost = ((w*beta[:, None]-flux)**2).sum(1)
        k = cost.argmin()
        print("blue sensitivity, omit largest residual", omit, shift[k], beta[k], cost[k])
        expected = [-14.6, 9.735, 11.587] if omit else [-20.2, 14.299, 48.255]
        np.testing.assert_allclose([shift[k], cost[k], cost[1000]], expected, atol=.005)
        assert beta[k] == 1


def offline():
    """Replay the reduced measurements. No archive or private cache is consulted."""
    import hashlib
    import json
    import numpy as np
    from figure import render
    from timing import prediction

    data = json.loads(LEDGER.read_text(encoding="utf-8"))
    m = data["clock"]
    digest = hashlib.sha256(json.dumps(m, indent=2, sort_keys=True).encode()).hexdigest()
    assert digest == "942629e5d9f1e17a735b096219bb15f2fedd337a3e33c00c8a6806d59e8fb62b"
    assert len(data["af"][0]) == 41 and len(set(data["af"][3])) == 5
    for exp in (4.42, 200, 600, 1800):
        t = np.linspace(-m["period"]/2, m["period"]/2, 5001)
        area = np.trapezoid(prediction(t+m["t0"], exp, m), t)
        np.testing.assert_allclose(area, m["width"]*m["depth"], rtol=2e-6)
    sectors = data["sectors"]
    assert set(sectors) == {"67", "94", "104", "105"}
    assert sum(a["n"] for a in sectors.values()) == 36656
    den, num = (np.array([a[key] for a in sectors.values()]) for key in ("xx", "xy"))
    beta = num.sum()/den.sum()
    jk = np.sqrt(3)*np.std((num.sum()-num)/(den.sum()-den))
    err = max(jk, 1/np.sqrt(den.sum()))
    assert round(beta, 2) == 4.28 and beta/(2*err) >= 5
    assert sum(num/np.sqrt(den) >= 2) >= 2
    trials = data["trials"]
    assert len(trials["vsx"]) == 120
    for fits in trials.values():
        for r in fits:
            np.testing.assert_allclose(r["gain"], max(0, r["xy"])**2/r["xx"])
    np.testing.assert_allclose(trials["fixed"][0]["gain"], beta**2*den.sum())
    assert max(r["gain"] for r in trials["vsx"]) < 9
    blue = [r for r in data["auxiliary"] if r["band"] == "bp"]
    assert 6.2 < max((r["y"]-r["pred"])/r["err"] for r in blue) < 6.4
    spectra = data["spectra"]
    for date, count, score in [("60558", 464, 14.94), ("60557", 468, 9.38)]:
        epoch = spectra[date]
        assert epoch["field"]["usable"] == count and epoch["field"]["passed"] == 0
        lines = epoch["nominal"]["lines"]
        sn = [lines[k]["flux"]/lines[k]["err"] for k in ("5876", "6678", "7065", "5016")]
        assert min(sn) > 2 and abs(sum(sn)/2-score) < .01
        assert epoch["arms"]["score"] > 9 and not epoch["mask"]["usable"]
    for k, gain in spectra["models"]["held_out_delta_chi2"].items():
        np.testing.assert_allclose(gain, sum(spectra["shapes"][k]["transfer"]))
    assert all(r["max_joint_sn"] < 2 for r in spectra["balmer"].values())
    colors(data)
    render(data)
    print("Verified forecast, TESS stacks, discrepant BP, both helium scores and figure.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    if sys.argv[1:] == ["--offline"]:
        offline()
        sys.exit()
    if sys.argv[1:] not in ([], ["--verify-only"], ["--export"]):
        raise SystemExit("Expected --offline, --verify-only, --export or no arguments")
    if len(sys.argv) == 1:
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
            "physical",
            "spectrum",
        ):
            print("Running", module, flush=True)
            subprocess.run([sys.executable, str(SCRIPTS / (module + ".py"))], env=ENV, check=True)
    verify()
    if "--verify-only" not in sys.argv:
        export()
        subprocess.run([sys.executable, __file__, "--offline"], env=ENV, check=True)
