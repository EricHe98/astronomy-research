"""Clean-clone verification: no network, no archive cache.

Recomputes blind orbit fits, profile edges, review sensitivities and Part B
template tests from the committed tables, checks stored census and angles
and the numbers the README quotes, and redraws the figure. The bootstrap
intervals and injections stay in evidence.json; `python analyse.py`
regenerates those too, in a few minutes.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from analyse import _rows, load  # noqa: E402
from analyse import part_b, review_from_files  # noqa: E402
from models import AlongScan, axis_angle, folded, profile_period  # noqa: E402


def close(a, b, tol, label):
    assert abs(a - b) <= tol, f"{label}: {a} vs {b}"


def main():
    e = json.loads((HERE / "evidence.json").read_text())
    sample, cat, transits, _ = load()
    a, b = e["part_a"], e["part_b"]

    assert len(sample) == 2389 and a["counts"]["mapped"] == 2306
    assert a["census"]["dr4"]["nss_two_body_orbit"] == 21
    assert a["census"]["dr4"]["nss_acceleration_astro"] == 7
    assert a["census"]["dr3"]["nss_two_body_orbit"] == 2
    assert len(a["orbits"]) == 13 and len(a["accelerations"]) == 7

    for row in a["orbits"]:
        m = AlongScan(_rows(transits, row["source_id"]))
        p, chi = m.scan()
        best, _ = m.peaks(p, chi, np.ptp(m.t))
        fit = m.kepler(best[0])
        close(fit["period"], row["blind"]["period"], 0.5 + 0.002 * fit["period"],
              row["name"] + " period")
        close(fit["inclination"], row["blind"]["inclination"], 0.5,
              row["name"] + " inclination")
        close(fit["score"], row["blind"]["score"], 0.02 * fit["score"] + 1,
              row["name"] + " score")

        pr = row["profile"]
        if pr["at_2024"]:
            at = profile_period(m, row["blind"], [2024 / row["blind"]["period"]])
            close(at["chi2_min"] - pr["chi2_min"], pr["at_2024"]["dchi2"], .002,
                  "MPA J1508 spectroscopic period")
        for edge, side in (("lo", "low"), ("hi", "high")):
            if pr["unbounded_" + side]:
                continue
            # Evaluate each quoted endpoint, independent of grid interpolation.
            check = profile_period(m, row["blind"], [pr[edge] / row["blind"]["period"]])
            close((check["chi2_min"] - pr["chi2_min"]) / pr["scale"], 1, .005,
                  row["name"] + " profile " + edge)

    by = {r["name"]: r for r in a["orbits"]}
    close(by["WeBo 1"]["blind"]["period"], 1405.9, 3, "WeBo 1 period quoted")
    close(float(folded(by["WeBo 1"]["blind"]["inclination"])), 74.6, 0.5, "WeBo 1 i")
    close(by["NGC 3132"]["blind"]["period"], 991.6, 3, "NGC 3132 period quoted")
    assert a["benchmarks"]["LoTr 5"]["recovered"] is True
    assert a["benchmarks"]["MPA J1508-6455"]["recovered"] is False
    assert a["benchmarks"]["LoTr 1"]["recovered"] is None
    assert a["alignment"]["statistic"]["n"] == 3
    assert a["alignment"]["statistic"]["headline"] is False
    pairs = {p["name"]: p for p in a["alignment"]["pairs"] if p.get("theta")}
    assert np.allclose(sorted(b["angle"] for b in pairs["WeBo 1"]["branches"]),
                       [13.3, 34.7], atol=0.8)
    close(pairs["LoTr 5"]["resolved"]["angle"], 29.3, 0.8, "LoTr 5 resolved axis")
    assert np.allclose(sorted(axis_angle(30, 150, 30, 60)), [0, 60], atol=1e-6)

    fresh = part_b()
    assert fresh["screened"] == b["screened"] == 1891
    assert fresh["discovery"] == b["discovery"] == 1706
    assert fresh["benchmark_summary"] == b["benchmark_summary"]
    assert fresh["benchmark_summary"]["recovered"] == 19
    promoted = [r["name"] for r in fresh["nominations"] if r["promoted"]]
    assert promoted == [r["name"] for r in b["nominations"] if r["promoted"]]
    assert "PTB 19" in promoted and len(promoted) == 4, promoted
    for new, old in zip(fresh["nominations"], b["nominations"]):
        assert new["name"] == old["name"]
        close(new["period"], old["period"], 1e-9, new["name"] + " period")
        if new["tess"] and old["tess"]:
            close(new["tess"]["target"]["z"], old["tess"]["target"]["z"], 0.05,
                  new["name"] + " TESS z")

    def compare(new, old, key):
        if isinstance(old, dict):
            assert set(new) == set(old), key
            for k in old:
                compare(new[k], old[k], f"{key}.{k}")
        elif isinstance(old, list):
            assert len(new) == len(old), key
            for i, (x, y) in enumerate(zip(new, old)):
                compare(x, y, f"{key}[{i}]")
        elif isinstance(old, float):
            np.testing.assert_allclose(new, old, rtol=5e-4, atol=5e-5, err_msg=key)
        else:
            assert new == old, key

    extra = review_from_files(a, fresh)
    compare(extra, e["retrospective"], "retrospective")
    assert fresh["benchmark_summary"]["exact"] == 2
    pair = extra["ptb19_ps1"]["positive"]["differential"]
    assert (pair["n"], pair["nights"]) == (51, 28)
    close(pair["scale"], .71, .005, "differential Pan-STARRS amplitude")
    close(pair["sigma"], .184, .005, "differential night error")
    assert extra["other_templates"]["n"] == 600
    assert extra["other_templates"]["count_ge4"] == 2
    close(extra["ptb19_alternation"]["alpha"], -3.34, .02, "alternating signal")
    close(extra["jitter"]["NGC 3132"]["min_abs_z_delete_group"], 1.34, .02,
          "HD 87892 RV support")
    np.testing.assert_allclose(extra["mass_envelopes"]["Pa 27"]["0.14"],
                               [.271, .418], atol=.001)
    visits = pd.read_csv(HERE / "visits.csv.gz", usecols=["source_id"],
                         dtype={"source_id": str})
    assert visits.source_id.nunique() == 2306
    total = sum(p.stat().st_size for p in HERE.iterdir()
                if p.suffix in (".gz", ".json", ".csv"))
    assert total < 10_000_000, total

    import figure
    figure.main()
    assert (HERE / "nebula-binaries.png").stat().st_size > 100_000
    readme = (HERE / "README.md").read_text()
    for text in ("1,406", "PTB 19", "LoTr 5", "Skydex", "External Handoff"):
        assert text in readme, text
    print(f"verify: census, 13 blind refits, alignment, Part B ({promoted}), "
          f"figure, {total/1e6:.1f} MB of data — all consistent")


if __name__ == "__main__":
    main()
