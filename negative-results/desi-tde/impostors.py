"""Labelled impostors, measured with exactly the hunt's code.

The DESI Transients Survey table gives DESI spectra of known supernovae of
several types, which is the fairest supernova calibration available because
the instrument, fiber and host dilution all match. Strong active nuclei and
stars come from the hunt's own measured set, where their identity isn't in
any doubt.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plots import cached  # noqa: E402
from retrieve import retrieve  # noqa: E402
from shortlist import tde_likeness  # noqa: E402
from spectra import measure  # noqa: E402
from tap import COLUMNS, query  # noqa: E402
from vet import vet  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
RAW = os.path.join(ROOT, "data", "raw")

# The DTS table's Z column isn't always the best redshift available, and a
# template shifted to the wrong rest frame isn't a fair template. SN
# 2021aexj carries Z = 0.0589 there, while the TNS redshift that Zhuang et
# al. tabulate for the same target is 0.047 and Davison et al. recover
# 0.051 from the DESI spectrum itself. JOURNAL.md reconciles the three.
TRUE_Z_OVERRIDES = {39628007786155359: 0.047}


def known_transients():
    d = pd.read_csv(os.path.join(RAW, "dts/x/DTS_DATA/final_table_all.csv"))
    d = d[d.obsdate.astype(str) < "2022-07-01"]  # DR1 era
    ids = ",".join(str(int(x)) for x in d.TARGETID)
    rows = query(f"SELECT {','.join(COLUMNS)} FROM desi_dr1.agngal "
                 f"WHERE targetid IN ({ids})")
    labels = {int(r.TARGETID): (r.type, str(r.name), r.Z) for r in d.itertuples()}
    rows["label"] = [labels.get(int(t), ("?", "", np.nan))[0] for t in rows.targetid]
    rows["name"] = [labels.get(int(t), ("?", "", np.nan))[1] for t in rows.targetid]
    rows["true_z"] = [TRUE_Z_OVERRIDES.get(
        int(t), labels.get(int(t), ("?", "", np.nan))[2]) for t in rows.targetid]
    return rows


def measure_rows(df, spectra, zcol="z"):
    rows = []
    for r in df.itertuples():
        key = (int(r.targetid), r.survey)
        if key not in spectra:
            continue
        w, f, iv, m = spectra[key]
        z = getattr(r, zcol)
        if not np.isfinite(z) or z <= 0 or z > 0.6:
            continue
        rows.append({**r._asdict(), **measure(w, f, iv, z, m),
                     **vet(w, f, iv, m, z)})
    out = pd.DataFrame(rows).drop(columns=["Index"], errors="ignore")
    if len(out):
        out["likeness"] = tde_likeness(out)
    return out


def main():
    known = known_transients()
    print(known.label.value_counts().to_string())
    spectra = retrieve(known, "known")
    # True redshift, because Redrock sometimes fails on a transient and the
    # question here is what the spectrum looks like when it's found.
    out = measure_rows(known, spectra, zcol="true_z")
    out.to_csv(os.path.join(HERE, "impostors-known.csv"), index=False)
    print(out.groupby("label").likeness.describe().to_string())
    cols = ["name", "label", "true_z", "likeness", "heii_snr", "halpha_snr",
            "oiii_snr", "blue_ratio", "core_wing", "ha_fwhm_kms0"]
    print(out.sort_values("likeness", ascending=False)[cols].head(40).to_string())


if __name__ == "__main__":
    main()
