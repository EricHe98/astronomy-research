"""Download everything and write the committed data files verbatim.

Network stage only. The committed tables carry the sufficient rows the
offline analysis needs, with identifiers as text and deterministic sorts
ending in source_id. Re-running this from a warm cache rewrites the same
bytes; re-running it cold takes a while, mostly in DataLink.

Usage: python obtain.py [census|screen|followup|all]
"""

import gzip
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool

import numpy as np
import pandas as pd

from archive import C, HERE, epoch_batches, epochs, tap
from census import dr3, query
from epochs import along_scan, photometry, radial_velocities
from jones import catalogue, match
from phot import prepare, search
from sample import build, gaia_sources

WD_3132 = "5420219732237743104"  # ionizing star; EDR3 5420219732233481472

COLS = {
    "nss_two_body_orbit": "source_id solution_type subtype period period_error "
        "eccentricity eccentricity_error inclination inclination_error "
        "arg_periastron pos_ascending_node pos_ascending_node_error "
        "semi_major_axis semi_major_axis_error parallax parallax_error "
        "significance gof efficiency flags semi_amplitude_primary "
        "semi_amplitude_primary_error center_of_mass_velocity mass_function "
        "astrometric_jitter t_periastron g_luminosity_ratio mass_ratio".split(),
    "nss_acceleration_astro": "source_id solution_type parallax parallax_error "
        "acceleration_ra acceleration_ra_error acceleration_dec "
        "acceleration_dec_error derivative_acceleration_ra "
        "derivative_acceleration_dec significance gof efficiency flags".split(),
    "nss_non_linear_spectro": ["source_id", "solution_type"],
    "nss_multiple_orbits": ["source_id", "solution_type", "period", "period2"],
    "vari_eclipsing_binary": "source_id frequency frequency_error reference_time "
        "global_ranking reduced_chi2 derived_primary_ecl_depth "
        "derived_secondary_ecl_depth derived_primary_ecl_duration "
        "g_signal_to_noise g_num_obs classification_score sample_classification".split(),
    "vari_compact_companion": ["source_id", "period", "period_error"],
    "vari_classifier_feature": "source_id ls_frequency ls_frequency_ls_power_g_fov "
        "ls_frequency_fap_log10_g_fov hybrid_frequency model_frequency "
        "model_half_frequency source_density_r100_arcsec".split(),
    "vari_classifier_result": "source_id classifier_name classifier_best_class_name "
        "classifier_best_class_prob prob_ecl prob_ea_eb prob_ew prob_ell prob_cv".split(),
    "nss_masses": "source_id m1 m1_lower m1_upper m2 m2_lower m2_upper fluxratio "
        "fluxratio_lower fluxratio_upper combination_method m1_ref flag".split(),
    "nss_resolved_pair": "source_id source_id_secondary solution_type separation "
        "separation_au parallax parallax_error "
        "curvature_relative_motion_significance gof_with_astrometric_jitter".split(),
    "nss_vim_fl": "source_id solution_type significance gof efficiency flags".split(),
}
DR3_COLS = {
    "nss_two_body_orbit": "source_id nss_solution_type period eccentricity "
        "inclination significance".split(),
    "vari_eclipsing_binary": ["source_id", "frequency", "frequency_error"],
    "nss_acceleration_astro": ["source_id", "nss_solution_type", "significance"],
    "nss_non_linear_spectro": ["source_id", "nss_solution_type"],
}


def write_csv(d, name, sort):
    d = d.sort_values(sort).reset_index(drop=True)
    path = HERE / name
    if name.endswith(".gz"):
        d.to_csv(path, index=False, lineterminator="\n", float_format="%.12g",
                 compression={"method": "gzip", "mtime": 0})
    else:
        d.to_csv(path, index=False, lineterminator="\n", float_format="%.12g")
    print(name, len(d), path.stat().st_size, flush=True)
    return d


def records(d, cols):
    if not len(d):
        return []
    cols = [c for c in cols if c in d.columns]
    d = d[cols].sort_values(["source_id"] + [c for c in cols[1:3]]).reset_index(drop=True)
    # pandas JSON keeps Int64 and turns NaN into null, which json can't do alone
    return json.loads(d.to_json(orient="records", double_precision=15))


def census_stage():
    d, counts = build()
    ids = d.source_id.dropna().tolist()
    src = gaia_sources(ids)
    f = query(ids)
    g = dr3(d.edr3.tolist())
    jones, jmeta = catalogue()
    jm = match(d, jones)

    # The 39 same-identifier sensitivity sources from Amendment 1.
    ng = tap("SELECT dr3_source_id, source_id, angular_distance, probable_match "
             f"FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(sorted(d.edr3))})",
             "dr3neighbourhood")
    un = set(d[d.source_id.isna()].edr3)
    same = sorted(un & set(ng[ng.dr3_source_id == ng.source_id].dr3_source_id))
    sens = query(same, tables=["nss_two_body_orbit", "nss_acceleration_astro",
                               "vari_eclipsing_binary", "nss_resolved_pair"], tag="sens")
    wd = query([WD_3132], tag="ngc3132wd")

    sample = d.merge(src, on="source_id", how="left", validate="m:1")
    sample["in_jones"] = sample.edr3.isin(jm)
    sample["jones_tables"] = sample.edr3.map(
        lambda k: ";".join(sorted({x["table"] for x in jm.get(k, [])})) or None)
    sample["jones_period"] = sample.edr3.map(
        lambda k: next((float(x["period"]) for x in jm.get(k, [])
                        if np.isfinite(x["period"])), np.nan))
    sample["sensitivity"] = sample.edr3.isin(same)
    write_csv(sample, "sample.csv.gz", ["png", "edr3"])

    hits = sorted(set(f["nss_two_body_orbit"].source_id)
                  | set(f["nss_acceleration_astro"].source_id))
    neighbours = {}
    for r in src[src.source_id.isin(hits)].itertuples():
        q = ("SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,"
             "pmra,pmdec,ruwe FROM gaiadr4.gaia_source "
             f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},"
             f"{10/3600})) AND phot_g_mean_mag<20")
        v = tap(q, "neigh")
        v["sep_arcsec"] = np.hypot((v.ra - r.ra) * np.cos(np.radians(r.dec)),
                                   v.dec - r.dec) * 3600
        neighbours[r.source_id] = records(
            v.rename(columns=dict(source_id="source_id")),
            "source_id sep_arcsec phot_g_mean_mag bp_rp parallax pmra pmdec ruwe".split())

    cat = dict(
        counts=counts, jones=jmeta, sensitivity_ids=same,
        dr4={k: records(v, COLS.get(k, ["source_id"])) for k, v in f.items()},
        dr3={k: records(v, DR3_COLS.get(k, ["source_id"])) for k, v in g.items()},
        sensitivity={k: records(v, COLS.get(k, ["source_id"])) for k, v in sens.items()},
        ngc3132_wd={k: records(v, COLS.get(k, ["source_id"])) for k, v in wd.items()},
        neighbours=neighbours,
        ngc3132_wd_source=records(gaia_sources([WD_3132], tag="ngc3132wd-src"),
                                  list(src.columns)),
    )
    blob = gzip.compress(json.dumps(cat, allow_nan=False, sort_keys=True).encode(),
                         mtime=0)
    (HERE / "catalogue.json.gz").write_bytes(blob)
    print("catalogue.json.gz", len(blob), flush=True)

    # Raw epochs for every orbit, acceleration and eclipsing hit, plus the
    # NGC 3132 ionizing star, whose catalogue entry is its bright neighbour.
    epoch_ids = sorted(set(hits) | set(f["vari_eclipsing_binary"].source_id) | {WD_3132})
    al = along_scan(epoch_batches("EPOCH_ASTROMETRY", epoch_ids, size=8, workers=6))
    if WD_3132 not in al:  # it wasn't in the original hit batches
        al.update(along_scan(epoch_batches("EPOCH_ASTROMETRY", [WD_3132], size=8)))
    rvs = radial_velocities(epoch_batches("EPOCH_PARAMETERS_RVS_SINGLE", epoch_ids,
                                          size=8, workers=6))
    rows = [dict(source_id=sid, t=r[0], scan_deg=r[1], parallax_factor=r[2],
                 along_mas=r[3], sigma_mas=r[4], n_ccd=int(r[5]))
            for sid, a in al.items() for r in a]
    write_csv(pd.DataFrame(rows), "transits.csv.gz", ["source_id", "t"])
    rows = [dict(source_id=sid, t=r[0], rv=r[1], rv_error=r[2])
            for sid, a in rvs.items() for r in a]
    write_csv(pd.DataFrame(rows), "velocities.csv.gz", ["source_id", "t"])
    return d, f


def photometry_stage():
    sample = pd.read_csv(HERE / "sample.csv.gz", dtype={"source_id": str, "edr3": str})
    ids = sorted(sample.source_id.dropna())

    def one(sid):
        return epochs("EPOCH_PHOTOMETRY", [sid])

    with ThreadPoolExecutor(32) as pool:
        parts = list(pool.map(one, ids))
    table = pd.concat([p for p in parts if len(p)], ignore_index=True)
    g = photometry(table)
    rows = [dict(source_id=sid, t=r[0], flux=r[1], flux_error=r[2], mag=r[3])
            for sid, a in g.items() for r in a]
    write_csv(pd.DataFrame(rows), "visits.csv.gz", ["source_id", "t"])


_VISITS = {}


def _screen_one(sid):
    C.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(sid.encode()).hexdigest()[:16]
    path = C / f"screen-{key}.json"
    if path.exists():
        return json.loads(path.read_text())
    t, y, e = prepare(_VISITS[sid])
    r = search(t, y, e, flips=32, seed=int(sid[-6:]))
    r = dict(source_id=sid, **{k: v for k, v in r.items() if k != "beta"},
             **{f"beta{i}": v for i, v in enumerate(r["beta"])})
    # Atomic per-source checkpoint: an interrupted run can leave a temporary
    # file behind, but it can't leave a half-written result we'll later trust.
    import os
    tmp = path.with_suffix(f".json.tmp{os.getpid()}")
    tmp.write_text(json.dumps(r, allow_nan=False))
    tmp.replace(path)
    return r


def screen_stage():
    global _VISITS
    visits = pd.read_csv(HERE / "visits.csv.gz", dtype={"source_id": str})
    _VISITS = {sid: g[["t", "flux", "flux_error", "mag"]].to_numpy(float)
               for sid, g in visits.groupby("source_id")}
    ids = sorted(sid for sid, a in _VISITS.items() if len(a) >= 40)
    print("screening", len(ids), flush=True)
    import multiprocessing as mp
    with mp.get_context("fork").Pool(14) as pool:
        out = []
        for i, r in enumerate(pool.imap_unordered(_screen_one, ids, chunksize=4), 1):
            out.append(r)
            if i % 250 == 0:
                print(i, flush=True)
    write_csv(pd.DataFrame(out), "screen.csv.gz", ["source_id"])


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    if stage in ("census", "all"):
        census_stage()
    if stage in ("photometry", "all"):
        photometry_stage()
    if stage in ("screen", "all"):
        screen_stage()
    if stage in ("followup", "all"):
        from followup import followup_stage
        from tess import tess_stage
        followup_stage()
        tess_stage()
