"""Independent archives: ZTF DR24 light curves and infrared cones.

ZTF queries take a wide cone on purpose. The target's own object is the
test, and every other object in the cone is a control that shares the
nebular background, the weather and most of the systematics.
"""

import io

import numpy as np
import pandas as pd

from archive import fetch

ZTF = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
IRSA = "https://irsa.ipac.caltech.edu/TAP/sync"


def ztf_cone(ra, dec, radius_arcsec=60.0):
    raw = fetch(ZTF, "ztf", params=dict(
        POS=f"CIRCLE {ra} {dec} {radius_arcsec/3600}", FORMAT="csv",
        COLLECTION="ztf_dr24"))
    if b"oid" not in raw[:500]:
        return pd.DataFrame()
    d = pd.read_csv(io.BytesIO(raw), dtype={"oid": str})
    if not len(d):
        return d
    d = d[(d.catflags == 0) & (d.magerr < 0.2)].copy()
    d["mjd"] = d.hjd - 2400000.5
    d["sep"] = np.hypot((d.ra - ra) * np.cos(np.radians(dec)), d.dec - dec) * 3600
    return d.sort_values(["oid", "filtercode", "mjd"])


def ztf_series(d, oid, band):
    g = d[(d.oid == oid) & (d.filtercode == band)].sort_values("mjd")
    if not len(g):
        return None
    # Relative flux, so brighter is positive like the Gaia series.
    med = g.mag.median()
    y = 10 ** (-0.4 * (g.mag - med)) - 1
    e = np.hypot(0.921 * g.magerr, 0.01)
    return g.mjd.to_numpy(float), np.asarray(y, float), np.asarray(e, float)


def ztf_target(d, max_sep=3.0):
    """Nearest ZTF object to the Gaia position, if one is really there."""
    if not len(d):
        return None
    near = d.groupby("oid").sep.min()
    oid = near.idxmin()
    return oid if near[oid] <= max_sep else None


def infrared(ra, dec, radius_arcsec=5.0):
    """2MASS and AllWISE cones. In a nebula these bound, they don't detect."""
    out = {}
    for tag, table, cols in (
        ("2mass", "fp_psc", "ra,dec,designation,j_m,j_msigcom,h_m,h_msigcom,k_m,k_msigcom,ph_qual"),
        ("allwise", "allwise_p3as_psd",
         "ra,dec,designation,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w4mpro,ph_qual,ext_flg"),
    ):
        q = (f"SELECT {cols} FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
             f"CIRCLE('ICRS',{ra},{dec},{radius_arcsec/3600:.8f}))")
        try:
            raw = fetch(IRSA, tag, params=dict(REQUEST="doQuery", QUERY=q,
                                               LANG="ADQL", FORMAT="csv"),
                        check=b"ra,dec")
            d = pd.read_csv(io.BytesIO(raw))
        except Exception as e:  # noqa: BLE001
            out[tag] = dict(status=str(e)[:160])
            continue
        if len(d):
            d["sep_arcsec"] = np.hypot((d.ra - ra) * np.cos(np.radians(dec)),
                                       d.dec - dec) * 3600
            d = d.sort_values("sep_arcsec")
            out[tag] = d.astype(object).where(d.notna(), None).to_dict("records")
        else:
            out[tag] = []
    return out
