"""Stage 3, first pass: the frozen ZTF pipeline on leads and controls."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ztf import lightcurve, summarise  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    leads = pd.read_csv(os.path.join(HERE, "shortlist.csv"))
    leads["kind"] = "lead"
    d = pd.read_csv(os.path.join(HERE, "measured.csv"))
    # Matched controls go through the same code: unambiguous active nuclei
    # and quiet galaxies at similar redshift, chosen before any light curve.
    agn = d[(d.spectype == "QSO") & (d.oiii_snr > 30)].head(8).copy()
    agn["kind"] = "agn-control"
    quiet = d[(d.spectype == "GALAXY") & (d.score < 2)].head(8).copy()
    quiet["kind"] = "quiet-control"
    known = d[d.targetid == 39633493369555948].copy()
    known["kind"] = "known-tde"
    allrows = pd.concat([leads, known, agn, quiet], ignore_index=True)
    out = []
    for r in allrows.itertuples():
        name = f"{r.kind}-{int(r.targetid)}"
        try:
            df = lightcurve(r.target_ra, r.target_dec, name)
            s = summarise(df, r.mean_mjd)
        except Exception as e:
            print(f"{name}: {e}", flush=True)
            s = {"n": 0}
        out.append({"targetid": int(r.targetid), "kind": r.kind, "z": r.z,
                    "mean_mjd": r.mean_mjd,
                    "likeness": getattr(r, "likeness", None), **s})
        print(name, s.get("n"), s.get("zg_excess_mag"), s.get("zg_peak_excess_mag"),
              s.get("zg_baseline_scatter"), flush=True)
    res = pd.DataFrame(out)
    res.to_csv(os.path.join(HERE, "ztf-summary.csv"), index=False)
    print(res.to_string())


if __name__ == "__main__":
    main()
