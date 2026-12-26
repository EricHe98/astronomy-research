"""The decision ledger: the top forty leads and every strong flare.

A lead qualifies for this table by ranking in the top forty on the
profile-fitted likeness, or by showing an excess of at least 0.4 magnitudes
in any ZTF band in the seven- or thirty-day window around its DESI coadd.
The green counts that the report quotes are a subset of that second group.

Verdicts stay deliberately narrow. ``untested`` means the object didn't get
an individual archival adjudication, or didn't get a usable ZTF test at the
DESI epoch at all, and it doesn't mean rejected. A large baseline scatter, a
quasar spectral type and activity before DESI all make an active nucleus the
obvious rival for many of these flares, but nobody checked those objects one
by one, so the ledger records the context in the reason and leaves the
verdict alone. ``no_strong_flare`` is equally specific: the usable windows
show no excess as large as 0.4 magnitudes, which a weak or host-dominated
disruption could still hide under.

Manual entries below carry the archival work recorded in archives.csv and
JOURNAL.md. Everything else comes from exposures.csv and alerce.csv, so a
rerun can't quietly promote an untested flare into a rejection. Identity
runs through targetid throughout, because rank only describes where an
object landed in one ranking. A rerun that reorders rows therefore changes
displayed ranks without handing one object's verdict or light curve to
another, and the assertions in main() stop the build if the tables stop
agreeing about which targets they hold.
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
FLARE = 0.4
WINDOWS = [f"{b}_{w}_excess" for b in ("zg", "zr", "zi") for w in ("w7", "w30")]

# targetid: (verdict, known, reason). The comment gives the rank in the
# committed ranking, for reading only.
MANUAL = {
    39628007786155359: (  # rank 1
        "known_transient", "2021aexj/Ia",
        "SN Ia 2021aexj, 12 days after TNS discovery; green excess 0.64 mag "
        "within seven days. DESI z=0.020 is wrong, and JOURNAL.md reconciles "
        "the TNS, STag and DTS redshifts."),
    39627842551552063: (  # rank 2
        "unclassified_flare", "",
        "No broker alert or transient report. Green light fell "
        "0.66 +/- 0.17 mag in 13.0 days from 1.08 mag above baseline, which "
        "favours an unreported supernova over a disruption, though the "
        "corrected template fits don't support that reading and nothing "
        "classifies it."),
    39633493369555948: (  # rank 3
        "known_tde", "2022emf/TDE",
        "Known TDE 2022emf, taken seven days before its public report; green "
        "excess 0.84 mag within thirty days. Its rank is retrospective, "
        "because the screen clauses and the ranking shapes both came from "
        "looking at it."),
    39627899170457132: (  # rank 4
        "untested", "",
        "No ZTF observation within 363 days after DESI or 434 days before it "
        "in green, so the epoch wasn't tested. The host looks like an active "
        "nucleus anyway: W1-W2 about 1.18 in Vega magnitudes and "
        "agn_maskbits=47109, which sets the Mg II, BPT, broad-line, optical "
        "and WISE AGN bits. ALeRCE lists ZTF23abmjbof 0.3 arcsec away, with "
        "firstmjd 61169 in the committed table, long after DESI."),
    39628117936968838: (  # rank 6
        "agn_or_misredshift", "",
        "Gaia and photometric quasar catalogues prefer z=2.8-3.7 over the "
        "DESI z=0.277, with WISE AGN colours and steady ZTF light."),
    39627782564610090: (  # rank 8
        "unclassified_flare", "",
        "No clean disposition. ZTF22aaaeohh alerted from 46 days before "
        "DESI to five days before it, red excess reached 0.68 mag in the "
        "thirty-day window and green stopped at 0.38, on a spectrum DESI "
        "calls a quasar. An active nucleus, a supernova and a disruption "
        "all remain available."),
    39628528085370460: (  # rank 9
        "agn_or_misredshift", "",
        "Variable active nucleus for a decade before DESI in Gaia and "
        "NEOWISE, with a green baseline scatter of 0.70 mag."),
    39627787912353461: (  # rank 11
        "agn_or_misredshift", "",
        "Variable active nucleus before DESI in Gaia and VarWISE, and steady "
        "within the DESI windows."),
    39627734132982387: (  # rank 13
        "known_transient", "AT2021txg",
         "AT2021txg, a reported supernova-like transient whose brightest "
         "cleaned ZTF point came about 197 days before DESI, so the timing "
         "doesn't cleanly tie the spectrum to the flare."),
    39628036651352323: (  # rank 18
        "known_transient", "2021too/Ib/c",
         "SN Ib/c 2021too, ZTF21abmjgwf, peaking about 96 days before DESI "
         "at 1.44 mag above the green baseline. DESI z=0.367 is wrong; the "
         "host's narrow lines in the same spectrum give z=0.0349."),
    39633090301134720: (  # rank 283
        "untested", "",
          "The clearest example of why the boundary had to shrink. ZTF22aaaybir "
          "alerted seven days after DESI, the green thirty-day excess is "
          "0.40 mag over 23 points with a peak of 0.74 mag two days before "
          "the spectrum, and the baseline scatter is only 0.11 mag. Nobody "
          "adjudicated it."),
}


def alerts_for(alerce, row, near_only=False):
    x = alerce[alerce.targetid == row.targetid].copy()
    if not len(x):
        return ""
    x["sep"] = np.sqrt(((x.meanra - row.target_ra)
                        * np.cos(np.radians(row.target_dec))) ** 2
                       + (x.meandec - row.target_dec) ** 2) * 3600
    x = x[x.sep < 2.0]
    if near_only and np.isfinite(row.min_mjd):
        x = x[(x.firstmjd <= row.max_mjd + 30) & (x.lastmjd >= row.min_mjd - 30)]
    return ";".join(sorted(x.oid.astype(str)))


def describe(row):
    """Mechanical context for a row nobody adjudicated individually."""
    bits = []
    if getattr(row, "multi_night_coadd", False) == True:  # noqa: E712
        bits.append(f"the coadd spans {row.coadd_span_days:.0f} days, so the "
                    "windows aren't short")
    if np.isfinite(getattr(row, "zg_scatter", np.nan)):
        bits.append(f"green baseline scatter {row.zg_scatter:.2f} mag")
    for name, col in (("before DESI", "zg_pre_excess"),
                      ("after DESI", "zg_post_excess")):
        if np.isfinite(getattr(row, col, np.nan)):
            bits.append(f"green excess {getattr(row, col):+.2f} mag {name}")
    if np.isfinite(getattr(row, "w1_w2_vega", np.nan)):
        bits.append(f"W1-W2 {row.w1_w2_vega:+.2f} Vega")
    return "; ".join(bits)


def main():
    v = pd.read_csv(os.path.join(HERE, "vetted.csv"))
    # Rank comes from the likeness ordering rather than the order rows happen
    # to sit in, and it only ever describes the display.
    v = v.sort_values("likeness", ascending=False, kind="mergesort")
    v["rank"] = range(1, len(v) + 1)
    e = pd.read_csv(os.path.join(HERE, "exposures.csv"))
    archives = pd.read_csv(os.path.join(HERE, "archives.csv"))
    alerce = pd.read_csv(os.path.join(HERE, "alerce.csv"))
    assert e.targetid.is_unique, "exposures.csv holds a target twice"
    assert archives.targetid.is_unique, "archives.csv holds a target twice"
    assert set(e.targetid) <= set(v.targetid), \
        "exposures.csv targets missing from vetted.csv"
    assert set(archives.targetid) <= set(v.targetid), \
        "archives.csv targets missing from vetted.csv"
    assert set(MANUAL) == set(archives.targetid), \
        "manual verdicts and archives.csv disagree about their targets"
    e["flare"] = (e[WINDOWS] >= FLARE).any(axis=1)
    keep = set(v[v["rank"] <= 40].targetid) | set(e[e.flare].targetid)
    selected = v[v.targetid.isin(keep)]
    # Exposures keep one epoch per target, so a galaxy with coadds in two
    # survey phases can't enter the ledger twice under one light curve.
    selected = selected.drop_duplicates("targetid", keep="first")
    assert selected.targetid.is_unique
    assert set(selected.targetid) == keep
    d = selected.merge(
        e.drop(columns=["rank", "z", "likeness", "mean_mjd", "min_mjd",
                        "max_mjd", "target_ra", "target_dec"], errors="ignore"),
        on="targetid", how="left", validate="one_to_one")
    assert set(e[e.flare].targetid) <= set(d.targetid), \
        "a strong flare has no ledger row"
    d["w1_w2_vega"] = -2.5 * np.log10(d.flux_w1 / d.flux_w2) + 0.64
    d["flare"] = d.flare.fillna(False).astype(bool)

    rows = []
    for r in d.sort_values("rank").itertuples():
        rank = int(r.rank)
        usable = any(getattr(r, f"{b}_status", None) == "usable"
                     for b in ("zg", "zr", "zi"))
        if int(r.targetid) in MANUAL:
            verdict, known, reason = MANUAL[int(r.targetid)]
        elif not usable:
            verdict, known = "untested", ""
            statuses = ", ".join(
                f"{b} {getattr(r, f'{b}_status', 'no_cached_lightcurve')}"
                if isinstance(getattr(r, f"{b}_status", None), str)
                else f"{b} no_cached_lightcurve"
                for b in ("zg", "zr", "zi"))
            reason = (f"No usable thirty-day ZTF point in any band "
                      f"({statuses}), so the DESI epoch wasn't tested.")
        elif r.flare:
            verdict, known = "untested", ""
            strongest = max((getattr(r, c), c) for c in WINDOWS
                            if np.isfinite(getattr(r, c, np.nan)))
            reason = (f"Strong flare ({strongest[1]} {strongest[0]:.2f} mag) "
                      "that didn't get an individual archival adjudication. "
                      f"Context only: {describe(r)}.")
        else:
            verdict, known = "no_strong_flare", ""
            gaps = [f"{b} {getattr(r, f'{b}_status')}" for b in ("zg", "zr", "zi")
                    if isinstance(getattr(r, f"{b}_status", None), str)
                    and getattr(r, f"{b}_status") != "usable"]
            reason = ("Usable ZTF windows show no excess as large as "
                      f"{FLARE:.1f} mag"
                      + (f" ({'; '.join(gaps)})" if gaps else "")
                      + f". Context: {describe(r)}.")
        rows.append({
            "rank": rank, "targetid": int(r.targetid), "survey": r.survey,
            "program": r.program, "spectype": r.spectype, "z_desi": r.z,
            "target_ra": r.target_ra, "target_dec": r.target_dec,
            "likeness": r.likeness, "score": r.score,
            "min_mjd": r.min_mjd, "max_mjd": r.max_mjd,
            "coadd_span_days": getattr(r, "coadd_span_days", r.max_mjd - r.min_mjd),
            "multi_night_coadd": getattr(r, "multi_night_coadd",
                                         (r.max_mjd - r.min_mjd) > 0.5),
            "agn_maskbits": int(r.agn_maskbits), "w1_w2_vega": r.w1_w2_vega,
            **{c: getattr(r, c, np.nan) for c in (
                "zg_status", "zg_scatter", "zg_w7_n", "zg_w7_excess",
                "zg_w30_n", "zg_w30_excess", "zg_pre_excess", "zg_post_excess",
                "zr_status", "zr_w30_excess", "zi_status", "zi_w30_excess")},
            "alerts": alerts_for(alerce, r),
            "alerts_near_epoch": alerts_for(alerce, r, near_only=True),
            "known": known, "verdict": verdict, "reason": reason,
        })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(HERE, "dispositions.csv"), index=False)
    print(len(out), out.verdict.value_counts().to_dict())


if __name__ == "__main__":
    main()
