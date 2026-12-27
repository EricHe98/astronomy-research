"""The frozen parent sample: union of two EDR3 central-star catalogues.

Chornay & Walton (2021) Rel >= 0.5, plus Gonzalez-Santamaria et al. (2021)
Groups A and B, keyed by EDR3 identifier and mapped to DR4 only through the
unique probable match in dr3_neighbourhood. See JOURNAL.md.
"""

import numpy as np
import pandas as pd

from archive import tap, vizier


def num(d, cols):
    for c in cols:
        d[c] = pd.to_numeric(d[c].astype(str).str.strip(), errors="coerce")
    return d


def chornay():
    d = vizier("J/A+A/656/A110/tablea1")
    d = num(d, ["RA_ICRS", "DE_ICRS", "Rel", "Sep", "pnRad", "rcomb"])
    d = d[d.Rel >= 0.5].copy()
    d["edr3"] = d.GaiaEDR3.str.strip()
    d["name_cw"] = d.Name.str.strip()
    d["png_cw"] = "PN G" + d.PNG.str.strip()
    return d[["edr3", "name_cw", "png_cw", "RA_ICRS", "DE_ICRS", "Rel", "Sep",
              "pnRad", "pnStat", "rcomb"]].rename(
        columns=dict(RA_ICRS="ra_cw", DE_ICRS="dec_cw", Rel="rel", Sep="sep_cw",
                     pnRad="pn_rad_arcsec", pnStat="pn_stat", rcomb="dist_cw_pc"))


def gonzalez():
    d = vizier("J/A+A/656/A51/tablea1")
    d["Group"] = d["Group"].str.strip()
    d = num(d, ["RA_ICRS", "DE_ICRS", "Dang", "AV", "(BP-RP)0"])
    d = d[d.Group.isin(["A", "B"])].copy()
    d["edr3"] = d.GaiaEDR3.str.strip()
    d["name_gs"] = d.OName.str.strip()
    d["png_gs"] = d.PNG.str.strip()
    return d[["edr3", "name_gs", "png_gs", "Group", "RA_ICRS", "DE_ICRS", "Dang",
              "AV", "(BP-RP)0"]].rename(
        columns=dict(Group="group_gs", RA_ICRS="ra_gs", DE_ICRS="dec_gs",
                     Dang="sep_gs", AV="av_gs", **{"(BP-RP)0": "bprp0_gs"}))


def build():
    cw, gs = chornay(), gonzalez()
    assert cw.edr3.is_unique and gs.edr3.is_unique
    d = cw.merge(gs, on="edr3", how="outer", validate="1:1")
    d["in_cw"] = d.rel.notna()
    d["in_gs"] = d.group_gs.notna()
    d["name"] = d.name_cw.where(d.name_cw.notna() & (d.name_cw != ""), d.name_gs)
    d["png"] = d.png_cw.where(d.png_cw.notna(), d.png_gs)
    d["ra_cat"] = d.ra_cw.where(d.ra_cw.notna(), d.ra_gs)
    d["dec_cat"] = d.dec_cw.where(d.dec_cw.notna(), d.dec_gs)
    # One nebula under two identifiers: keep both, flag the dispute.
    counts = d.png.map(d.png.value_counts())
    d["disputed_counterpart"] = counts > 1

    ids = ",".join(sorted(d.edr3))
    ng = tap(
        "SELECT dr3_source_id, source_id, angular_distance, probable_match "
        f"FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids})",
        "dr3neighbourhood",
    )
    probable = ng[ng.probable_match.astype(str).isin(["true", "True", "1"])]
    n_prob = probable.groupby("dr3_source_id").size()
    unique = probable[probable.dr3_source_id.map(n_prob) == 1]
    d = d.merge(
        unique.rename(columns=dict(dr3_source_id="edr3", source_id="source_id",
                                   angular_distance="match_sep_mas"))
        [["edr3", "source_id", "match_sep_mas"]],
        on="edr3", how="left", validate="1:1",
    )
    d["n_probable"] = d.edr3.map(n_prob).fillna(0).astype("Int64")
    d["n_neighbours"] = d.edr3.map(ng.groupby("dr3_source_id").size()).fillna(0).astype("Int64")
    d = d.sort_values(["png", "edr3"]).reset_index(drop=True)
    return d, dict(chornay_rel05=len(cw), gonzalez_ab=len(gs), union=len(d),
                   both=int((d.in_cw & d.in_gs).sum()),
                   cw_only=int((d.in_cw & ~d.in_gs).sum()),
                   gs_only=int((~d.in_cw & d.in_gs).sum()),
                   mapped=int(d.source_id.notna().sum()),
                   disputed=int(d.disputed_counterpart.sum()),
                   same_id=int((d.source_id == d.edr3).sum()))


SOURCE_FIELDS = (
    "source_id, ra, dec, ref_epoch, parallax, parallax_error, pmra, pmdec, "
    "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, "
    "ruwe, astrometric_excess_noise, ipd_gof_harmonic_amplitude, "
    "ipd_frac_multi_peak, astrometric_gof_al, astrometric_n_good_obs_al, "
    "phot_g_n_obs, radial_velocity, radial_velocity_error, teff, logg, ag"
)


def gaia_sources(ids, tag="sources"):
    """DR4 main catalogue plus the uniform single-star astrometry.

    gaia_source suppresses several diagnostics when an orbit replaces the
    five-parameter solution, so ruwe and friends come from
    all_source_astrometry for every row alike.
    """
    ids = sorted(str(i) for i in ids if isinstance(i, str) or np.isfinite(i))
    out = []
    for i in range(0, len(ids), 800):
        chunk = ",".join(ids[i:i + 800])
        main = tap(f"SELECT {SOURCE_FIELDS} FROM gaiadr4.gaia_source "
                   f"WHERE source_id IN ({chunk})", tag)
        single = tap(
            "SELECT source_id, ruwe AS ruwe_single, "
            "astrometric_excess_noise AS excess_single, "
            "ipd_gof_harmonic_amplitude AS ipd_harm_single, "
            "ipd_frac_multi_peak AS ipd_multi_single, "
            "astrometric_gof_al AS gof_al_single, "
            "parallax AS parallax_single, parallax_error AS parallax_single_error "
            f"FROM gaiadr4.all_source_astrometry WHERE source_id IN ({chunk})",
            tag + "-single",
        )
        flags = tap(
            "SELECT source_id, non_single_star, has_epoch_astrometry, "
            "has_epoch_photometry, has_epoch_rv "
            f"FROM gaiadr4.all_source_flags WHERE source_id IN ({chunk})",
            tag + "-flags",
        )
        out.append(main.merge(single, on="source_id", how="left", validate="1:1")
                   .merge(flags, on="source_id", how="left", validate="1:1"))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


if __name__ == "__main__":
    d, counts = build()
    print(counts)
    print(d[d.source_id.isna()][["png", "name", "edr3", "n_probable", "n_neighbours"]])
    for name in ("LoTr 5", "LoTr 1", "MPA J1508", "NGC 3132", "WeBo 1", "Hen 2-187",
                 "Fr 2-2", "Fr 2-15", "M 3-4"):
        hit = d[d.name.fillna("").str.contains(name.replace(" ", ""), regex=False)
                | d.name.fillna("").str.contains(name, regex=False)
                | d.name_gs.fillna("").str.contains(name.replace(" ", ""), regex=False)]
        print(name, hit[["png", "name", "name_gs", "edr3", "source_id", "rel", "group_gs"]].to_string(index=False))
