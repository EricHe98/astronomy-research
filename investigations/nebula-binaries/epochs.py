"""Reduce Gaia DR4 DataLink epoch products to the rows the fits use.

Astrometry becomes one median per transit over the CCDs Gaia used.
Photometry keeps every G visit with at least five CCDs; excursions aren't
clipped, because an excursion is sometimes the eclipse we came for.
Times stay in TCB days since JD 2455197.5 unless a caller converts them.
"""

import numpy as np
import pandas as pd


def _vector(x):
    return np.array(str(x).strip("()").split(","), float)


def along_scan(table):
    """Transit medians keyed by source: t, scan angle, parallax factor, AL, sigma."""
    out = {}
    for sid, t in table.groupby("source_id"):
        rows = []
        for z in t.itertuples():
            ok = np.array([u.strip() == "true"
                           for u in str(z.used_by_agis_al).strip("()").split(",")])
            ok[0] = False  # SM errors are badly underestimated; AF1-AF9 only
            if not ok.any():
                continue
            a, sig = _vector(z.centroid_pos_al), _vector(z.centroid_pos_error_al)
            theta = _vector(z.scan_pos_angle)
            dt = (_vector(z.obs_time_tcb) + float(z.obs_time_bary_corr)) / 86400e9
            pf = float(z.parallax_factor_al)
            ok &= np.isfinite(a + sig + theta + dt + pf) & (sig > 0)
            if not ok.any():
                continue
            rows.append([np.median(dt[ok]), np.median(theta[ok]), pf,
                         np.median(a[ok]),
                         max(0.05, np.median(sig[ok]) / np.sqrt(ok.sum())),
                         int(ok.sum())])
        if rows:
            out[str(sid)] = np.array(sorted(rows))
    return out


def photometry(table, band="g"):
    """Visits keyed by source: t (TCB d), flux, flux error, magnitude."""
    out = {}
    need = [f"{band}_obs_time", f"{band}_flux", f"{band}_flux_error", f"{band}_mag",
            f"{band}_n_obs"]
    if not set(need) <= set(table.columns):
        return out
    for sid, t in table.groupby("source_id"):
        d = pd.DataFrame({c: pd.to_numeric(t[c], errors="coerce") for c in need})
        d.columns = ["t", "flux", "ferr", "mag", "n"]
        d = d[(d.n >= 5) & (d.flux > 0) & (d.ferr > 0)].dropna().sort_values("t")
        if len(d):
            out[str(sid)] = d[["t", "flux", "ferr", "mag"]].to_numpy(float)
    return out


def radial_velocities(table):
    out = {}
    if "radial_velocity" not in table.columns:
        return out
    for sid, t in table.groupby("source_id"):
        d = pd.DataFrame(dict(
            t=pd.to_numeric(t.obs_time_rv, errors="coerce"),
            rv=pd.to_numeric(t.radial_velocity, errors="coerce"),
            e=pd.to_numeric(t.radial_velocity_error, errors="coerce"),
            valid=t.rv_validity_flag.astype(str).isin(["true", "True", "1"]),
        ))
        d = d[d.valid & (d.e > 0)].dropna().sort_values("t")
        if len(d):
            out[str(sid)] = d[["t", "rv", "e"]].to_numpy(float)
    return out


def to_mjd_tdb(t_tcb_days):
    """TCB days since JD 2455197.5 to MJD TDB, for ground-based comparison."""
    from astropy.time import Time

    return Time(np.asarray(t_tcb_days, float) + 2455197.5, format="jd", scale="tcb").tdb.mjd
