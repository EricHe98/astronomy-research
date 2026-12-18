"""Recheck reported overlaps using interpolation on the common time interval only."""
import argparse
import csv
import hashlib
import io
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from footprints import ASTRO,CAT,CACHE,HERE,SOURCE,load,OUT

ZEN="https://zenodo.org/api/records/25105944/files/"
TABLE="Roman1083_KBO_candidates_table.csv"
POS="Roman1083_KBO_candidates_group_astrometry.csv"
FILES={TABLE:"af32b38693054a40c0477d15532454ab675925fe9cd73cd1dce5a5e1780c2996",
       POS:"2e1eae5d9c2142744cb7541b7ada30f3d230482ebc814e737a796939762be92a",
       ASTRO:load(OUT/"astrometry_sources.json")[ASTRO]["sha256"],
       CAT:"70ee033ada7b38509528b2a1d5c27898b80db63ae6ab7f905e67ae6d8380dca6"}


def get(name,fetch):
    path=CACHE/name
    if fetch and not path.exists():
        url=SOURCE+name if name in (ASTRO,CAT) else ZEN+name+"/content"
        r=requests.get(url,timeout=60)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==FILES[name]
        path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==FILES[name]
    return pd.read_csv(path)


def matches(fetch):
    CACHE.mkdir(exist_ok=True,parents=True)
    table,group,astro,catalog=[get(n,fetch) for n in (TABLE,POS,ASTRO,CAT)]
    assert len(catalog)==13 and len(table)==23
    for r in catalog.itertuples():
        track=astro[astro.designation==r.designation]
        cases=[]
        for name,g in group.groupby("name"):
            g=g.sort_values("mjd")
            overlap=track[track.mjd.between(g.mjd.min(),g.mjd.max())]
            if len(overlap)<2:
                continue
            x=(np.interp(overlap.mjd,g.mjd,g.ra_deg)-overlap.ra_deg)*3600*np.cos(np.deg2rad(overlap.dec_deg))
            y=(np.interp(overlap.mjd,g.mjd,g.dec_deg)-overlap.dec_deg)*3600
            d=np.hypot(x,y)
            cases.append((float(np.median(d)),name,len(overlap),float(np.max(d))))
        cases.sort()
        sep,name,count,worst=cases[0]
        other=table[table.name==name].iloc[0]
        same=sep<1.
        yield dict(id=r.designation,primary=int(r.designation<="NMSR08"),nearest=name,
            n_comparable_tracks=len(cases),n_input=len(track),common_epochs=count,
            median_arcsec=round(sep,4),max_arcsec=round(worst,4),runner_up_arcsec=round(cases[1][0],4),
            status="unmatched" if not same else ("flagged" if other.flagged else "overlap"),
            jimenez_F146=r.f146_mag,mathur_F146=other.F146_AB if same else "",
            difference_mag=round(r.f146_mag-other.F146_AB,2) if same else "")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    rows=list(matches(args.fetch))
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    if args.check:
        assert (HERE/"overlap.csv").read_text()==buf.getvalue()
    else:
        (HERE/"overlap.csv").write_text(buf.getvalue(),encoding="utf-8",newline="\n")
    for status in ("overlap","flagged","unmatched"):
        print(status,[(r["id"],r["difference_mag"]) for r in rows if r["status"]==status])
