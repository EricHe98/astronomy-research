"""Independent photometry for the Part B nominations.

ASAS-SN V3 is the primary archive because it answers and it covers both
hemispheres. Every cone keeps the neighbouring stars too, since a control
that shares the nebular background is worth more than a formal error bar.
ZTF gets attempted per nomination and its failures stay in the metadata.
Times land in TCB days since JD 2455197.5, the Gaia epoch convention, so
phase comparisons don't quietly absorb a time-system offset.
"""

import json

import numpy as np
import pandas as pd
import requests
from astropy.time import Time

from archive import C, HERE
from obtain import write_csv
from partb import nominations


def to_tcb(bjd):
    return Time(np.asarray(bjd, float), format="jd", scale="tdb").tcb.jd - 2455197.5


def asassn(client, sid, ra, dec):
    """Target plus up to three neighbours within an arcminute, cached per star."""
    cone = client.cone_search(float(ra), float(dec), 60, units="arcsec")
    if not cone:
        return [], dict(status="no ASAS-SN source within 60 arcsec")
    cone = sorted(cone, key=lambda r: r["sep_arcsec"])
    target = cone[0] if cone[0]["sep_arcsec"] <= 8 else None
    rows, used = [], []
    chosen = ([target] if target else []) + [r for r in cone if r is not target][:3]
    for star in chosen:
        path = C / f"asassn-{star['star_id']}.csv.gz"
        if not path.exists():
            lc = client.star_lc(star["star_id"], product="subtracted_ref", cols="full")
            d = lc.to_pandas()
            tmp = path.with_suffix(".tmp.gz")
            d.to_csv(tmp, index=False)
            tmp.replace(path)
        d = pd.read_csv(path)
        d = d[(d.quality == 0) & np.isfinite(d.flux) & (d.flux_err > 0)]
        used.append(dict(star_id=int(star["star_id"]), sep=float(star["sep_arcsec"]),
                         target=bool(target and star is target), n=len(d)))
        times = to_tcb(d.bjd.to_numpy(float))
        for r, tt in zip(d.itertuples(), times):
            rows.append(dict(source_id=sid, archive="ASAS-SN", object=str(star["star_id"]),
                             band=r.band, sep_arcsec=float(star["sep_arcsec"]),
                             target=bool(target and star is target),
                             t_tcb=float(tt), flux=float(r.flux),
                             flux_error=float(r.flux_err)))
    return rows, dict(cone=len(cone), used=used,
                      target_sep=float(target["sep_arcsec"]) if target else None)


def ztf(sid, ra, dec):
    """Two honest attempts. IRSA has been returning proxy errors all week."""
    path = C / f"ztf-{sid}.csv"
    failed = C / f"ztf-{sid}.failed"
    if failed.exists():
        return [], dict(status=f"unavailable: {failed.read_text()}")
    if not path.exists():
        last = None
        for _ in range(2):
            try:
                r = requests.get(
                    "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                    params=dict(POS=f"CIRCLE {ra} {dec} {60/3600}", FORMAT="csv",
                                COLLECTION="ztf_dr24"), timeout=90)
                if r.ok and b"oid" in r.content[:500]:
                    tmp = path.with_suffix(".tmp")
                    tmp.write_bytes(r.content)
                    tmp.replace(path)
                    break
                last = f"HTTP {r.status_code}, {len(r.content)} bytes"
            except Exception as e:  # noqa: BLE001
                last = str(e)[:200]
        if not path.exists():
            failed.write_text(str(last))
            return [], dict(status=f"unavailable: {last}")
    d = pd.read_csv(path, dtype={"oid": str})
    if not len(d):
        return [], dict(status="empty cone")
    d = d[(d.catflags == 0) & (d.magerr < 0.2)].copy()
    d["sep"] = np.hypot((d.ra - ra) * np.cos(np.radians(dec)), d.dec - dec) * 3600
    near = d.groupby("oid").sep.min().sort_values()
    target = near.index[0] if near.iloc[0] <= 3 else None
    rows = []
    for oid in list(near.index[:4]):
        g = d[d.oid == oid]
        times = to_tcb(g.hjd.to_numpy(float))
        for r, tt in zip(g.itertuples(), times):
            rows.append(dict(source_id=sid, archive="ZTF", object=str(oid),
                             band=r.filtercode, sep_arcsec=float(near[oid]),
                             target=bool(oid == target),
                             t_tcb=float(tt),
                             flux=float(10 ** (-0.4 * r.mag)),
                             flux_error=float(0.921 * r.magerr * 10 ** (-0.4 * r.mag))))
    return rows, dict(objects=int(d.oid.nunique()), target=target)


def followup_stage():
    from asassnV3 import Client

    n = nominations()
    client, rows, meta = Client(), [], {}
    for _, r in n.iterrows():
        print(r["name"], r.source_id, round(r.period, 5), round(r.power, 3), flush=True)
        entry = {}
        try:
            got, entry["asassn"] = asassn(client, r.source_id, r.ra, r.dec)
            rows += got
        except Exception as e:  # noqa: BLE001
            entry["asassn"] = dict(status=str(e)[:250])
        try:
            got, entry["ztf"] = ztf(r.source_id, r.ra, r.dec)
            rows += got
        except Exception as e:  # noqa: BLE001
            entry["ztf"] = dict(status=str(e)[:250])
        meta[r.source_id] = entry
        print(" ", entry, flush=True)
    d = pd.DataFrame(rows)
    # ASAS-SN takes exposure pairs minutes apart from several cameras.
    # Fifteen-minute medians keep every period in the search intact while
    # the committed file stays a reasonable size; ZTF rows pass through.
    keys = ["source_id", "archive", "object", "band", "sep_arcsec", "target"]
    d["bin"] = np.where(d.archive == "ASAS-SN", np.floor(d.t_tcb * 96), np.arange(len(d)))
    d = (d.groupby(keys + ["bin"], as_index=False)
           .agg(t_tcb=("t_tcb", "median"), flux=("flux", "median"),
                flux_error=("flux_error", lambda z: float(np.median(z) / np.sqrt(len(z))))))
    write_csv(d.drop(columns=["bin"]), "external.csv.gz",
              ["source_id", "archive", "object", "band", "t_tcb"])
    (HERE / "external.json").write_text(
        json.dumps(meta, allow_nan=False, indent=1, sort_keys=True, default=str) + "\n")
