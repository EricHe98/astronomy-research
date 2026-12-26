"""ZTF at the actual DESI dates, with neighbouring sources removed.

The first summary pooled every catalogue source within five arcseconds and
took a median over 240 days. Both choices were wrong for short flares, as an
independent reviewer showed. This version keeps the nearest clean source in
each band, requires it to lie within two arcseconds, and reports the light
curve in short windows around the DESI exposures together with the nearest
epoch on either side.

Two flags keep the table from overstating what it tested. Each band carries
a status, because a blank excess can mean no clean source, too few distant
points for a baseline, or a good baseline with nothing near the DESI epoch,
and those aren't the same failure. The row also carries the coadd span,
because a DESI coadd can join exposures months apart; the widest span here
is 342 days, and a nominal thirty-day window around that coadd runs for
more than a year.

Passing --controls runs the cached active-nucleus and quiet-galaxy light
curves through the same cleaned() and windows() helpers, which is how the
control table ought to have been built in the first place. The committed
exposures-controls.csv predates that option and records an earlier cache
state, so REPRODUCE.md treats it as an archived snapshot rather than output
a fresh run will match row for row.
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


BANDS = ("zg", "zr", "zi")


def windows(df, lo, hi):
    out = {}
    centre = (lo + hi) / 2
    for b in BANDS:
        out[f"{b}_status"] = "no_clean_source"
        out[f"{b}_n_clean"] = 0
        out[f"{b}_baseline_n"] = 0
    if not len(df):
        return out
    for b, g in df.groupby("filtercode"):
        if b not in BANDS:
            continue
        g = g.sort_values("mjd")
        base = g[np.abs(g.mjd - centre) > 400]
        out[f"{b}_n_clean"] = len(g)
        out[f"{b}_baseline_n"] = len(base)
        out[f"{b}_sep"] = float(np.median(g.sep))
        before = g[g.mjd < lo]
        after = g[g.mjd > hi]
        out[f"{b}_dt_before"] = float(lo - before.mjd.max()) if len(before) else np.nan
        out[f"{b}_dt_after"] = float(after.mjd.min() - hi) if len(after) else np.nan
        if len(base) < 10:
            out[f"{b}_status"] = "missing_baseline"
            continue
        baseline = np.median(base.mag)
        scatter = 1.4826 * np.median(np.abs(base.mag - baseline))
        out[f"{b}_baseline"] = baseline
        out[f"{b}_scatter"] = scatter
        for name, a, c in [("w7", lo - 7, hi + 7), ("w30", lo - 30, hi + 30),
                           ("pre", lo - 120, lo - 7), ("post", hi + 7, hi + 120),
                           ("late", hi + 120, hi + 400)]:
            x = g[(g.mjd >= a) & (g.mjd <= c)]
            out[f"{b}_{name}_n"] = len(x)
            out[f"{b}_{name}_excess"] = (baseline - np.median(x.mag)
                                         if len(x) else np.nan)
            out[f"{b}_{name}_peak"] = (baseline - np.min(x.mag)
                                       if len(x) else np.nan)
        out[f"{b}_status"] = ("usable" if out[f"{b}_w30_n"]
                              else "no_near_observation")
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
        # One cached light curve per target, so a galaxy with coadds in two
        # survey phases keeps only its highest-ranked epoch here.
        r = r.iloc[0]
        try:
            d = cleaned(pd.read_csv(p), r.target_ra, r.target_dec)
        except Exception:
            continue
        span = float(r.max_mjd - r.min_mjd)
        rows.append({"rank": int(r["rank"]), "targetid": tid, "z": r.z,
                     "likeness": r.likeness, "mean_mjd": r.mean_mjd,
                     "min_mjd": r.min_mjd, "max_mjd": r.max_mjd,
                     "coadd_span_days": span,
                     # Same-night exposures sit within a tenth of a day of
                     # each other in this sample, so half a day separates
                     # one night from several without any close calls.
                     "multi_night_coadd": span > 0.5,
                     "coadd_numexp": int(r.coadd_numexp),
                     "target_ra": r.target_ra, "target_dec": r.target_dec,
                     **windows(d, r.min_mjd, r.max_mjd)})
    out = pd.DataFrame(rows).sort_values("rank")
    flags = ["coadd_span_days", "multi_night_coadd", "coadd_numexp"] + [
        f"{b}_{k}" for b in BANDS for k in ("status", "n_clean", "baseline_n")]
    out = out[[c for c in out.columns if c not in flags] + flags]
    out.to_csv(os.path.join(HERE, "exposures.csv"), index=False)
    cols = ["rank", "targetid", "z", "zg_w7_n", "zg_w7_excess", "zg_w30_excess",
            "zg_pre_excess", "zg_post_excess", "zg_dt_before", "zg_dt_after",
            "zr_w7_excess", "zr_w30_excess"]
    print(len(out))
    print(out[[c for c in cols if c in out]].head(40).to_string())
    print("\nstrongest cleaned w30 excess")
    print(out.sort_values("zg_w30_excess", ascending=False)[[c for c in cols if c in out]].head(30).to_string())


def build_controls(measured, paths):
    """Window measurements for cached control light curves.

    Coordinates and exposure dates come from measured.csv, keyed by
    targetid. A target with coadds in two survey phases keeps its first
    measured epoch, matching the one-light-curve-per-target limit the lead
    table already carries.
    """
    by_target = {int(r.targetid): r for r in
                 measured.drop_duplicates("targetid").itertuples()}
    rows = []
    for path in sorted(paths):
        match = re.search(r"(agn-control|quiet-control)-(\d+)\.csv$",
                          os.path.basename(path))
        if not match:
            continue
        kind, tid = match.group(1), int(match.group(2))
        r = by_target.get(tid)
        if r is None:
            continue
        try:
            d = cleaned(pd.read_csv(path), r.target_ra, r.target_dec)
        except Exception:
            continue
        span = float(r.max_mjd - r.min_mjd)
        rows.append({"kind": kind, "targetid": tid, "survey": r.survey,
                     "z": r.z, "min_mjd": r.min_mjd, "max_mjd": r.max_mjd,
                     "coadd_span_days": span, "multi_night_coadd": span > 0.5,
                     **windows(d, r.min_mjd, r.max_mjd)})
    out = pd.DataFrame(rows)
    if len(out):
        assert out.targetid.is_unique, "a control target appears twice"
        out = out.sort_values(["kind", "targetid"])
    return out


def controls():
    measured = pd.read_csv(os.path.join(HERE, "measured.csv"))
    paths = glob.glob(os.path.join(ROOT, "data/raw/ztf/*-control-*.csv"))
    out = build_controls(measured, paths)
    out.to_csv(os.path.join(HERE, "exposures-controls.csv"), index=False)
    print(len(out), out.kind.value_counts().to_dict() if len(out) else {})


if __name__ == "__main__":
    if "--controls" in sys.argv[1:]:
        controls()
    else:
        main()
