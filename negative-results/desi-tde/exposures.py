"""ZTF at the actual DESI dates, with neighbouring sources removed.

The first summary pooled every catalogue source within five arcseconds and
took a median over 240 days. Both choices were wrong for short flares, as an
independent reviewer showed. This version keeps the nearest clean source in
each band, requires it to lie within two arcseconds, and reports the light
curve in short windows around the DESI exposures together with the nearest
epoch on either side.
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")


def cleaned(df, ra, dec):
    df = df[(df.catflags == 0) & (df.magerr < 0.5)].copy()
    if not len(df):
        return df
    df["sep"] = np.sqrt(((df.ra - ra) * np.cos(np.radians(dec))) ** 2
                        + (df.dec - dec) ** 2) * 3600
    keep = []
    for band, g in df.groupby("filtercode"):
        med = g.groupby("oid").sep.median()
        near = med[med <= 2.0]
        if len(near):
            # Most epochs among nearby sources, because the very nearest
            # catalogue entry is sometimes a sparse secondary field.
            counts = g[g.oid.isin(near.index)].groupby("oid").size()
            keep.append(g[g.oid == counts.idxmax()])
    return pd.concat(keep) if keep else df.iloc[:0]


def windows(df, lo, hi):
    out = {}
    centre = (lo + hi) / 2
    for b, g in df.groupby("filtercode"):
        g = g.sort_values("mjd")
        base = g[np.abs(g.mjd - centre) > 400]
        if len(base) < 10:
            continue
        baseline = np.median(base.mag)
        scatter = 1.4826 * np.median(np.abs(base.mag - baseline))
        out[f"{b}_baseline"] = baseline
        out[f"{b}_scatter"] = scatter
        out[f"{b}_sep"] = float(np.median(g.sep))
        before = g[g.mjd < lo]
        after = g[g.mjd > hi]
        out[f"{b}_dt_before"] = float(lo - before.mjd.max()) if len(before) else np.nan
        out[f"{b}_dt_after"] = float(after.mjd.min() - hi) if len(after) else np.nan
        for name, a, c in [("w7", lo - 7, hi + 7), ("w30", lo - 30, hi + 30),
                           ("pre", lo - 120, lo - 7), ("post", hi + 7, hi + 120),
                           ("late", hi + 120, hi + 400)]:
            x = g[(g.mjd >= a) & (g.mjd <= c)]
            out[f"{b}_{name}_n"] = len(x)
            out[f"{b}_{name}_excess"] = (baseline - np.median(x.mag)
                                         if len(x) else np.nan)
            out[f"{b}_{name}_peak"] = (baseline - np.min(x.mag)
                                       if len(x) else np.nan)
    return out


def main():
    v = pd.read_csv(os.path.join(HERE, "vetted.csv"))
    v["rank"] = range(1, len(v) + 1)
    rows = []
    for p in glob.glob(os.path.join(ROOT, "data/raw/ztf/lead-*.csv")):
        tid = int(re.search(r"lead-(\d+)", p).group(1))
        r = v[v.targetid == tid]
        if not len(r):
            continue
        r = r.iloc[0]
        try:
            d = cleaned(pd.read_csv(p), r.target_ra, r.target_dec)
        except Exception:
            continue
        rows.append({"rank": int(r["rank"]), "targetid": tid, "z": r.z,
                     "likeness": r.likeness, "mean_mjd": r.mean_mjd,
                     "min_mjd": r.min_mjd, "max_mjd": r.max_mjd,
                     "target_ra": r.target_ra, "target_dec": r.target_dec,
                     **windows(d, r.min_mjd, r.max_mjd)})
    out = pd.DataFrame(rows).sort_values("rank")
    out.to_csv(os.path.join(HERE, "exposures.csv"), index=False)
    cols = ["rank", "targetid", "z", "zg_w7_n", "zg_w7_excess", "zg_w30_excess",
            "zg_pre_excess", "zg_post_excess", "zg_dt_before", "zg_dt_after",
            "zr_w7_excess", "zr_w30_excess"]
    print(len(out))
    print(out[[c for c in cols if c in out]].head(40).to_string())
    print("\nstrongest cleaned w30 excess")
    print(out.sort_values("zg_w30_excess", ascending=False)[[c for c in cols if c in out]].head(30).to_string())


if __name__ == "__main__":
    main()
