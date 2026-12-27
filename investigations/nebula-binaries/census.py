"""Gaia DR4 and DR3 non-single-star and variability tables for a set of ids."""

import pandas as pd

from archive import tap

PRIMARY = ["nss_two_body_orbit", "nss_acceleration_astro", "nss_non_linear_spectro",
           "nss_multiple_orbits", "vari_eclipsing_binary", "vari_compact_companion",
           "vari_classifier_result", "vari_classifier_feature"]
SENSITIVITY = ["nss_masses", "nss_resolved_pair", "nss_vim_fl",
               "nss_two_body_orbit_supp", "nss_acceleration_astro_supp",
               "nss_multiple_orbits_supp", "nss_resolved_pair_supp"]
# Correlation blobs are large and nothing downstream uses them.
DROP = ["solution_id", "correlations", "harmonic_model_params_g",
        "harmonic_model_params_g_error", "harmonic_model_params_bp",
        "harmonic_model_params_bp_error", "harmonic_model_params_rp",
        "harmonic_model_params_rp_error"]


def query(ids, tables=PRIMARY + SENSITIVITY, schema="gaiadr4", tag="census"):
    ids = sorted(str(i) for i in ids)
    found = {}
    for table in tables:
        parts = []
        for i in range(0, len(ids), 800):
            chunk = ",".join(ids[i:i + 800])
            parts.append(tap(f"SELECT * FROM {schema}.{table} "
                             f"WHERE source_id IN ({chunk})", f"{tag}-{schema}-{table}"))
        d = pd.concat([p for p in parts if len(p.columns)], ignore_index=True)
        d = d.drop(columns=[c for c in DROP if c in d.columns])
        if "flags" in d.columns:
            d["flags"] = pd.to_numeric(d["flags"], errors="coerce").astype("Int64")
        found[table] = d.sort_values("source_id").reset_index(drop=True) if len(d) else d
        print(schema, table, len(d), d.source_id.nunique() if len(d) else 0, flush=True)
    return found


def dr3(ids):
    return query(ids, ["nss_two_body_orbit", "vari_eclipsing_binary",
                       "nss_acceleration_astro", "nss_non_linear_spectro"],
                 schema="gaiadr3", tag="dr3")
