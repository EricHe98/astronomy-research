"""Audit JWST metadata across the two target positions and seven original comparison regions."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import numpy as np
from astropy import units as u
from astroquery.mast import MastMissions

from inventory import CACHE, HERE, FIELD, RA, DEC

FILTERS = ("F162M","F164N","F212N")
SNAPSHOT = CACHE/"revisit_jwst_20261218.json"


def signed_edge(poly,offset):
    # Local tangent-plane coordinates, positive inside. Allow nonconvex outlines.
    vertices=np.array(poly.split(),dtype=float).reshape(-1,2)
    v=(vertices-[RA,DEC])*[3600*np.cos(np.deg2rad(DEC)),3600]-offset
    inside=False
    closest=np.inf
    for a,b in zip(v,np.roll(v,1,axis=0)):
        if (a[1]>0)!=(b[1]>0):
            if a[0]-(b[0]-a[0])*a[1]/(b[1]-a[1])>0:
                inside=not inside
        delta=b-a
        t=np.clip(-(a@delta)/max(delta@delta,1.e-25),0,1)
        closest=min(closest,np.linalg.norm(a+t*delta))
    return float(closest if inside else -closest)


def build():
    if not SNAPSHOT.exists():
        q=MastMissions(mission="jwst").query_region(FIELD,radius=110*u.arcsec,limit=12000)
        assert len(q)<12000
        selected=[{k:str(r[k]) for k in q.colnames} for r in q if r["instrume"]=="NIRCAM"]
        SNAPSHOT.write_text(json.dumps(selected),encoding="utf-8")
    records=json.loads(SNAPSHOT.read_text())
    positions={str(v["identifier"]):v["center"] for v in json.loads((HERE/"result.json").read_text())["regions"]}
    assert len(positions)==9
    rows=[]
    for r in sorted(records,key=lambda v:v["fileSetName"]):
        bands=[b for b in FILTERS if b in r["opticalElements"]]
        if not bands:
            continue
        row={k:r[k] for k in ("fileSetName","program","date_obs","exp_type","productLevel",
                               "access","publicReleaseDate","opticalElements")}
        row["geometry_sha256"]=hashlib.sha256(r["s_region"].encode()).hexdigest()
        parts=[x.replace("ICRS","").strip() for x in r["s_region"].split("POLYGON") if x.strip()]
        for label,xy in positions.items():
            row["edge_"+label]=round(max(signed_edge(a,xy) for a in parts),3)
        rows.append(row)
    print(len(records),"NIRCam records",len(rows),"selected",
          sum(r["productLevel"]=="3" for r in rows),"aggregate rows")
    for label in positions:
        relevant=[r for r in rows if r["productLevel"]!="3" and r["edge_"+label]>=0]
        print(label,Counter((r["program"],next(b for b in FILTERS if b in r["opticalElements"])) for r in relevant),
              "8155 best edge",max(r["edge_"+label] for r in rows if r["program"]=="8155"))
    return rows


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    rows=build()
    output=io.StringIO()
    w=csv.DictWriter(output,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    path=HERE/"repeat_coverage.csv"
    if args.check:
        assert path.read_text()==output.getvalue()
    else:
        path.write_text(output.getvalue(),encoding="utf-8",newline="\n")
