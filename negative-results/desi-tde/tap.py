"""Queries against NOIRLab's public mirror of DESI DR1.

The catalogue file is 8.7 GB and the archive serves it slowly, so the screen
runs server-side and only the surviving rows travel. REPRODUCE.md gives the
catalogue URL for anyone who wants to check the screen offline.
"""
import io
import time

import pandas as pd
import requests

URL = "https://datalab.noirlab.edu/tap/sync"

# The eligible sample, exactly as frozen in JOURNAL.md. Secondary-target
# bits get excluded in every phase, because those include transient
# follow-up and this hunt is meant to be serendipitous.
ELIGIBLE = """
  (main_primary OR sv_primary)
  AND survey IN ('main','sv1','sv2','sv3')
  AND z BETWEEN 0.01 AND 0.45
  AND zwarn = 0
  AND scnd_target = 0 AND sv1_scnd_target = 0
  AND sv2_scnd_target = 0 AND sv3_scnd_target = 0
"""

def _snr(flux, ivar):
    # Postgres sorts NaN above every number, so a missing fit would pass
    # any threshold unless the NaN gets excluded explicitly.
    return (f"(CASE WHEN {ivar} > 0 AND {ivar} <> 'NaN'::float "
            f"AND {flux} <> 'NaN'::float THEN {flux} * SQRT({ivar}) ELSE 0 END)")


SNR = {
    "heii_snr_cat": _snr("heii_4686_flux", "heii_4686_flux_ivar"),
    "ha_broad_snr_cat": _snr("halpha_broad_flux", "halpha_broad_flux_ivar"),
    "hb_broad_snr_cat": _snr("hbeta_broad_flux", "hbeta_broad_flux_ivar"),
    "hb_snr_cat": _snr("hbeta_flux", "hbeta_flux_ivar"),
    "ha_snr_cat": _snr("halpha_flux", "halpha_flux_ivar"),
}

SCREEN = f"""
  (({SNR['heii_snr_cat']} >= 4
      AND ({SNR['ha_broad_snr_cat']} >= 3 OR {SNR['hb_broad_snr_cat']} >= 3))
   OR {SNR['heii_snr_cat']} >= 7
   OR ({SNR['ha_broad_snr_cat']} >= 6 AND halpha_broad_sigma >= 1200
       AND oiii_5007_flux < halpha_broad_flux)
   OR ({SNR['hb_snr_cat']} >= 6 AND {SNR['ha_snr_cat']} >= 3
       AND oiii_5007_flux = 0)
   OR ({SNR['heii_snr_cat']} >= 3 AND {SNR['hb_snr_cat']} >= 3))
"""

COLUMNS = [
    "targetid", "survey", "program", "healpix", "target_ra", "target_dec",
    "z", "zerr", "spectype", "min_mjd", "mean_mjd", "max_mjd",
    "coadd_numexp", "coadd_exptime", "coadd_fiberstatus", "logmstar",
    "bgs_target", "desi_target", "agn_maskbits", "opt_uv_type", "ir_type",
    "flux_w1", "flux_w2", "flux_ivar_w1", "flux_ivar_w2",
    "heii_4686_flux", "heii_4686_flux_ivar", "hbeta_flux", "hbeta_flux_ivar",
    "hbeta_broad_flux", "hbeta_broad_flux_ivar", "hbeta_broad_sigma",
    "oiii_5007_flux", "oiii_5007_flux_ivar", "halpha_flux",
    "halpha_flux_ivar", "halpha_broad_flux", "halpha_broad_flux_ivar",
    "halpha_broad_sigma", "halpha_broad_vshift", "nii_6584_flux",
    "nii_6584_flux_ivar", "sii_6716_flux", "sii_6731_flux", "oi_6300_flux",
    "nev_3426_flux", "nev_3426_flux_ivar", "random_id",
]


def query(sql, tries=6):
    """Run one SQL query; the service is anonymous and read-only."""
    from urllib.parse import quote_plus
    url = ("https://datalab.noirlab.edu/query/query?sql=" + quote_plus(sql)
           + "&ofmt=csv&out=None&async=False&drop=False&profile=default")
    headers = {"Content-Type": "text/ascii", "X-DL-TimeoutRequest": "1200",
               "X-DL-AuthToken": "anonymous.0.0.anon_access"}
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, headers=headers, timeout=1250)
            if r.status_code != 200:
                raise RuntimeError(f"{r.status_code}: {r.text[:400]}")
            if r.text.startswith("Error"):
                raise ValueError(r.text[:500])
            return pd.read_csv(io.StringIO(r.text))
        except ValueError:
            raise
        except Exception as e:
            last = e
            print(f"  query try {i+1} failed: {str(e)[:160]}", flush=True)
            time.sleep(15 * (i + 1))
    raise RuntimeError(f"query failed after {tries} tries: {last}")
