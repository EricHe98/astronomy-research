import gzip
import json
from pathlib import Path

root = Path(__file__).resolve().parent
import numpy as np
import pandas as pd

# Non-overlapping infrared test (added after independent review).
# For every qualifying Gaia run: baseline = NEOWISE visits ending at least
# 2 years before the dip; event = 2 years before the dip through 1 year
# after it ends. Stars without 3 baseline visits are reported, not scored.
ir = {r["source_id"]: r for r in json.loads(gzip.decompress((root / "ir.json.gz").read_bytes()))}
runs = json.load(open(root / "runs.json"))
c = pd.read_csv(
    root / "classified.csv"
    if (root / "classified.csv").exists()
    else root / "classified.csv.gz"
)


def build(origin=55197.0):
    rows = []
    for sid, qs in runs.items():
        sid = int(sid)
        r = ir.get(sid, {})
        v = pd.DataFrame(r.get("visits", []))
        best = None
        for q in qs:
            dip = origin + q["t0"]
            end = origin + q["t1"]
            if len(v) == 0:
                continue
            base = v[v.mjd < dip - 2 * 365.25]
            ev = v[(v.mjd >= dip - 2 * 365.25) & (v.mjd <= end + 365.25)]
            if len(base) < 3 or len(ev) < 2:
                continue
            b2, b1 = base.w2.median(), base.w1.median()
            s = np.sort(ev.w2)
            cand = dict(
                run_t0=q["t0"],
                run_span=q["span"],
                run_depth=q["depth"],
                nbase=len(base),
                base_w2=b2,
                base_range2=float(base.w2.max() - base.w2.min()),
                bright2=float(b2 - s[0]),
                bright2_2nd=float(b2 - s[1]),
                bright1=float(b1 - ev.loc[ev.w2.idxmin(), "w1"]),
                peak_mjd=float(ev.loc[ev.w2.idxmin(), "mjd"]),
                dip_mjd=dip,
            )
            if best is None or cand["bright2_2nd"] > best["bright2_2nd"]:
                best = cand
        row = dict(source_id=sid, nqual=len(qs))
        for k in (
            "K",
            "W1_2010",
            "W2_2010",
            "W3_2010",
            "W4_2010",
            "aw_ccf",
            "nvisit_ir",
        ):
            row[k] = r.get(k)
        if best:
            row.update(best)
        rows.append(row)
    d = pd.DataFrame(rows).merge(c, on="source_id", suffixes=("", "_g"))
    d["W1W2_2010"] = d.W1_2010 - d.W2_2010
    d["K_W2"] = d.K - d.W2_2010
    # Clean baseline: bare-star colours AND a flat pre-dip NEOWISE series.
    d["clean_baseline"] = (
        d.W1W2_2010.between(-0.2, 0.18) & (d.K_W2 < 0.4) & (d.base_range2 < 0.1)
    )
    d["scored"] = d.bright2.notna()
    cols = [
        "source_id",
        "ra",
        "dec",
        "phot_g_mean_mag",
        "bp_rp",
        "MG",
        "ruwe",
        "depth",
        "span",
        "nruns",
        "nqual",
        "run_t0",
        "run_span",
        "run_depth",
        "K",
        "W1_2010",
        "W2_2010",
        "W3_2010",
        "W1W2_2010",
        "K_W2",
        "clean_baseline",
        "scored",
        "nbase",
        "base_w2",
        "base_range2",
        "bright2",
        "bright2_2nd",
        "bright1",
        "peak_mjd",
        "dip_mjd",
        "aw_ccf",
    ]
    d = d[cols].sort_values(
        ["bright2_2nd", "source_id"], ascending=[False, True],
        kind="mergesort", na_position="last",
    )
    # Descriptive triage only. Do not redefine the frozen ranking.
    d["disposition"] = np.select(
        [~d.scored, d.source_id.eq(4066318531598567424),
         d.source_id.eq(5076722404106123264), d.source_id.eq(4068713817747203328),
         d.source_id.eq(2995576720721521280), d.source_id.eq(6029709019267704320),
         d.source_id.eq(467113569310860672), d.source_id.eq(4892933709766599808),
         d.bright2_2nd.le(0), d.bright1.le(0)],
        ["insufficient coverage", "HD 166191 benchmark", "saturation risk and unstable baseline",
         "crowded flagged field and opposite W1", "dusty recurrent dipper, impact inconclusive",
         "clean tier leader but opposite W1", "flagged and unstable baseline",
         "opposite W1", "no sustained W2 rise", "no W1 rise at W2 peak"],
        default="lower score, no individual inference",
    )
    return d


if __name__ == "__main__":
    d = build()
    d.to_csv(root / "leads.csv", index=False)
    print(
        len(d),
        "sustained-dip stars;",
        int(d.scored.sum()),
        "with a 2-year baseline;",
        int(d.clean_baseline.sum()),
        "clean",
    )
    print(d.head(20).round(3).to_string())
