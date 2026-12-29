"""Clean-clone verification: no network, no archive cache.

Reads evidence.json, refits the blind orbits and Part B tests from the
committed tables, checks quoted census, alignment and mass numbers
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
from analyse import part_b  # noqa: E402
from models import AlongScan, axis_angle, folded  # noqa: E402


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
    assert all(-0.07 < r["parallax_bias"] < -0.05 for r in a["orbits"])
    close(1000 / by["NGC 3132"]["parallax_corrected"], 818, 2, "NGC corrected distance")
    close(by["WeBo 1"]["masses"]["m2_l0.0"][0][1], 0.65, 0.02, "WeBo dark mass")
    assert by["Fr 2-2"]["profile"]["hi"] - by["Fr 2-2"]["profile"]["lo"] > 5
    assert len(a["rvs_orbits"]) == 3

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
