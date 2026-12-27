"""Pull DR4 data for the full fixed sample, without outcome cuts."""

import gzip
import io
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

from roster import ESA, C, tap

S = pd.read_csv("sample.csv", dtype={"dr4": str, "dr3": str})
fields = {
    "gaia_source": "ra,dec,ref_epoch,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,astrometric_excess_noise,ipd_gof_harmonic_amplitude,ipd_frac_multi_peak,astrometric_gof_al,astrometric_n_good_obs_al,radial_velocity,radial_velocity_error",
    "all_source_astrometry": "dec,pmdec,pmra,ref_epoch,ra,astrometric_n_good_obs_al,ipd_gof_harmonic_amplitude,ipd_frac_multi_peak,astrometric_gof_al,astrometric_excess_noise,parallax,parallax_error,ruwe",
    "all_source_rvs": "rv_nb_transits,rv_std_dev,rv_std_dev_robust,rv_chisq_pvalue,rv_amplitude_robust,rv_mean_of_errors,rv_renormalised_gof",
    "all_source_flags": "has_epoch_astrometry,has_epoch_photometry,has_epoch_rv,has_epoch_rvs,non_single_star",
    "nss_two_body_orbit": "*",
    "nss_acceleration_astro": "*",
    "nss_non_linear_spectro": "*",
    "nss_multiple_orbits": "*",  # retrospective sensitivity only
    "nss_two_body_orbit_supp": "*",
    "nss_acceleration_astro_supp": "*",
}


def gaia(k):
    ids = ",".join(S.dr4)
    what = "source_id," + fields[k] if fields[k] != "*" else "*"
    return tap(
        f"SELECT {what} FROM gaiadr4.{k} WHERE source_id IN ({ids})", C / (k + ".csv")
    )


def epochs(kind, ids):
    path = C / f"{kind}_{ids[0]}.csv.gz"
    if not path.exists():
        params = dict(
            RETRIEVAL_TYPE=kind,
            ID=",".join(ids),
            RELEASE="Gaia DR4",
            FORMAT="csv",
            DATA_STRUCTURE="DATAMODEL_GAIA",
            VALID_DATA="false",
        )
        for trial in range(5):
            try:
                r = requests.get(
                    ESA + "data-server/data", params=params, timeout=(20, 160)
                )
                r.raise_for_status()
                b = r.content
                if len(b) < 40 or b.lstrip().startswith(b"<"):
                    raise ValueError(b[:200])
                break
            except Exception:
                if trial == 4:
                    raise
                time.sleep(2**trial)
        if b.startswith(b"PK"):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                blobs = [
                    z.read(p) for p in z.namelist() if p.endswith((".csv", ".csv.gz"))
                ]
        else:
            blobs = [b]
        parts = []
        for buf in blobs:
            if buf[:2] == b"\x1f\x8b":
                buf = gzip.decompress(buf)
            if b"source_id" not in buf[:800]:
                raise ValueError(buf[:170])
            parts.append(pd.read_csv(io.BytesIO(buf), dtype=str))
        a = pd.concat(parts, ignore_index=True)
        assert set(a.source_id) <= set(ids)
        a.to_csv(path, index=False, compression="gzip")
    return pd.read_csv(
        path, dtype={"source_id": str, "transit_id": str}, low_memory=False
    )


def batch(kind):
    f = gaia("all_source_flags")
    col = {
        "EPOCH_PHOTOMETRY": "has_epoch_photometry",
        "EPOCH_ASTROMETRY": "has_epoch_astrometry",
        "EPOCH_PARAMETERS_RVS_SINGLE": "has_epoch_rv",
    }[kind]
    ids = sorted(f.loc[f[col], "source_id"])
    b = 8 if kind == "EPOCH_ASTROMETRY" else 25
    return pd.concat(
        [epochs(kind, ids[i : i + b]) for i in range(0, len(ids), b)], ignore_index=True
    )


def inspect(k):
    try:
        t = (batch if k.startswith("EPOCH") else gaia)(k)
        print(k, "complete", list(t.columns)[:4], flush=True)
    except Exception as e:
        raise RuntimeError(f"Gaia query failed: {k}") from e


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(inspect, fields))
        batch("EPOCH_ASTROMETRY")
