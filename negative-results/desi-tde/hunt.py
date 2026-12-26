"""Stage 2: measure every screened spectrum on its pixels and rank them.

No ZTF or WISE data enters this file. shortlist.py fits profiles to the
window leads this stage produces, and only then do crossmatch.py and
check_many.py open the independent archives.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from retrieve import retrieve  # noqa: E402
from spectra import measure  # noqa: E402
from tap import COLUMNS, ELIGIBLE, SCREEN, query  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
RAW = os.path.join(ROOT, "data", "raw")


def screened():
    path = os.path.join(RAW, "desi", "screened.csv")
    if os.path.exists(path):
        return pd.read_csv(path)
    # Sliced by redshift, because one scan of 18 million rows outlives the
    # connection even though the database itself is happy to run it.
    parts = []
    edges = [0.01, 0.08, 0.15, 0.22, 0.30, 0.38, 0.451]
    for lo, hi in zip(edges, edges[1:]):
        part = query(f"SELECT {','.join(COLUMNS)} FROM desi_dr1.agngal "
                     f"WHERE {ELIGIBLE} AND {SCREEN} AND z >= {lo} AND z < {hi}")
        print(f"  z {lo}-{hi}: {len(part)}", flush=True)
        parts.append(part)
    df = pd.concat(parts, ignore_index=True)
    df.to_csv(path, index=False)
    return df


def is_lead(d):
    """The lead cuts, set from calibration before the hunt was ranked."""
    broad = (np.clip(d.heii_flux, 0, None)
             + np.clip(d.halpha_pixel_flux, 0, None) / 3)
    helium = d.heii_snr >= 2.5
    hydrogen = (d.halpha_snr >= 6) & (d.hbeta_snr >= 3)
    return ((d.score >= 9) & (helium | hydrogen) & (d.oiii_flux < broad)
            & (d.heii_sigma_kms.between(1000, 9000) | ~helium))


def priority(d):
    """Retrieval order only. The archive is slow, so spectra that could
    plausibly lead arrive first, while the full screened set still gets
    measured before anything gets claimed."""
    def snr(f, i):
        return (d[f] * np.sqrt(d[i].clip(lower=0))).fillna(0)
    he = snr("heii_4686_flux", "heii_4686_flux_ivar")
    ha_b = snr("halpha_broad_flux", "halpha_broad_flux_ivar")
    hb = snr("hbeta_flux", "hbeta_flux_ivar")
    return (np.minimum(he, 25) + 0.15 * np.minimum(ha_b, 100)
            + 0.3 * np.minimum(hb, 30) + 8 * (d.oiii_5007_flux == 0)
            + 5 * np.clip(d.halpha_broad_sigma / 2000, 0, 2)
            - 12 * np.log10(1 + d.oiii_5007_flux / np.maximum(d.hbeta_flux, 1))
            + 10 * np.clip(d.heii_4686_flux / np.maximum(d.hbeta_flux, 1), 0, 1)
            - 30 * (d.program == "backup"))


def main():
    import sys as _sys
    start = int(_sys.argv[1]) if len(_sys.argv) > 1 else 0
    stop = int(_sys.argv[2]) if len(_sys.argv) > 2 else None
    df = screened()
    df["priority"] = priority(df)
    df = df.sort_values("priority", ascending=False).reset_index(drop=True)
    df.to_csv(os.path.join(HERE, "screened_ranked.csv"), index=False)
    print(f"screened: {len(df)}, tranche {start}:{stop}", flush=True)
    df = df.iloc[start:stop]
    os.environ["RETRIEVE_PATHS"] = "1"
    paths = retrieve(df, f"hunt{start}")
    by_key = {(int(r.targetid), r.survey): r for r in df.itertuples()}
    rows = []
    # One cached batch in memory at a time; holding 14,000 spectra at once
    # got the process killed.
    for path in paths:
        d = np.load(path, allow_pickle=True)
        for i in range(len(d["targetid"])):
            r = by_key.get((int(d["targetid"][i]), str(d["survey"][i])))
            if r is None:
                continue
            rows.append({**r._asdict(),
                         **measure(d["wavelength"], d["flux"][i],
                                   d["ivar"][i], r.z, d["mask"][i])})
        d.close()
    out = pd.DataFrame(rows).drop(columns=["Index"], errors="ignore")
    out["lead"] = is_lead(out)
    out = out.sort_values("score", ascending=False)
    out.to_csv(os.path.join(HERE, f"measured-{start}.csv"), index=False)
    print(f"measured {len(out)}, leads {int(out.lead.sum())}")
    cols = ["targetid", "survey", "z", "score", "heii_snr", "bowen4100_snr",
            "hbeta_snr", "halpha_snr", "oiii_flux", "heii_flux",
            "halpha_pixel_flux",
            "blue_ratio", "mean_mjd"]
    print(out[out.lead][cols].head(40).to_string())


if __name__ == "__main__":
    main()
