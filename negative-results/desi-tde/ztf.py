"""The reserved test: ZTF DR24 light curves, one pipeline for everyone.

Catalogue light curves measure the host and any flare together, which is
what the amplitude test needs. A spectrum that demands a bright blue
continuum on a known date has to show that light in ZTF, and a galaxy that
stays steady for years isn't hosting a disruption, whatever its spectrum
looked like on one night.
"""
import io
import os
import time

import numpy as np
import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
CACHE = os.path.join(ROOT, "data", "raw", "ztf")
URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def lightcurve(ra, dec, name, radius_deg=0.0014, tries=12):
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, f"{name}.csv")
    if os.path.exists(path) and os.path.getsize(path) > 200:
        return pd.read_csv(path)
    params = {"POS": f"CIRCLE {ra} {dec} {radius_deg}",
              "BAD_CATFLAGS_MASK": 32768, "FORMAT": "CSV"}
    last = None
    for i in range(tries):
        try:
            r = requests.get(URL, params=params, timeout=300)
            print(f"  {name} try {i}: {r.status_code} {len(r.content)} bytes", flush=True)
            if r.status_code == 200 and len(r.content) > 200:
                open(path, "wb").write(r.content)
                return pd.read_csv(io.StringIO(r.text))
            last = r.text[:300]
        except Exception as e:
            last = str(e)[:200]
            print(f"  {name} try {i} failed: {last}", flush=True)
        time.sleep(3)
    raise RuntimeError(f"ZTF query failed for {name}: {last}")


def summarise(df, mjd_desi):
    """Pre-registered numbers, identical for candidates and controls."""
    if df is None or not len(df):
        return {"n": 0}
    cols = {c.lower(): c for c in df.columns}
    t = df[cols.get("hmjd", cols.get("mjd"))].to_numpy(float)
    mag = df[cols["mag"]].to_numpy(float)
    err = df[cols["magerr"]].to_numpy(float)
    band = df[cols.get("filtercode", cols.get("filterid"))].astype(str).to_numpy()
    out = {"n": int(len(df)), "tmin": float(np.min(t)), "tmax": float(np.max(t))}
    for b in sorted(set(band)):
        k = (band == b) & np.isfinite(mag) & (err < 0.5)
        if k.sum() < 10:
            continue
        tt, mm = t[k], mag[k]
        # Baseline from well away from the DESI epoch, in both directions.
        base = np.abs(tt - mjd_desi) > 400
        near = np.abs(tt - mjd_desi) <= 120
        before = tt < mjd_desi - 400
        after = tt > mjd_desi + 400
        out[f"{b}_n"] = int(k.sum())
        out[f"{b}_baseline"] = float(np.median(mm[base])) if base.sum() > 5 else np.nan
        out[f"{b}_baseline_scatter"] = (
            float(1.4826 * np.median(np.abs(mm[base] - np.median(mm[base]))))
            if base.sum() > 5 else np.nan)
        out[f"{b}_near_n"] = int(near.sum())
        out[f"{b}_near_median"] = float(np.median(mm[near])) if near.any() else np.nan
        out[f"{b}_near_brightest"] = float(np.min(mm[near])) if near.any() else np.nan
        out[f"{b}_brightest"] = float(np.min(mm))
        out[f"{b}_brightest_mjd"] = float(tt[np.argmin(mm)])
        out[f"{b}_before"] = float(np.median(mm[before])) if before.sum() > 5 else np.nan
        out[f"{b}_after"] = float(np.median(mm[after])) if after.sum() > 5 else np.nan
        if np.isfinite(out[f"{b}_baseline"]) and near.any():
            out[f"{b}_excess_mag"] = out[f"{b}_baseline"] - out[f"{b}_near_median"]
            out[f"{b}_peak_excess_mag"] = out[f"{b}_baseline"] - out[f"{b}_near_brightest"]
    return out
