"""Enumerate published Kepler targets, neighbours and Roman geometry before any new photometry."""
import csv
import hashlib
import io
import json
from pathlib import Path

from astroquery.mast import MastMissions
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
CACHE=HERE.parents[1]/"data/cache/neighbours"
NASA="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
BASE=("kepid,kepoi_name,kepler_name,ra,dec,koi_disposition,koi_pdisposition,koi_score,"
      "koi_kepmag,koi_model_snr,koi_time0bk,koi_period,koi_duration,koi_depth,koi_prad,"
      "koi_num_transits,koi_tce_plnt_num")
OFFSET=",".join("koi_"+frame+"_"+coord+err for frame in ("dicco","dikco")
                for coord in ("mra","mdec","msky") for err in ("","_err"))
Q="select "+BASE+" from q1_q17_dr25_koi order by kepid,kepoi_name"
FURLAN={"-source":"J/AJ/153/71/table8","-out.all":1,"-out.max":50000}
# Fung, 2026-12-17, Skydex roman-1087-kepler-companions. These are reported separations only.
WREN={7211141:(1.225,3.14),3756264:(1.726,5.13),12406749:(2.191,5.56),
      6962109:(2.250,6.75),11125613:(2.280,4.42),12459913:(2.382,5.77)}


def acquire(name,url,params):
    path=CACHE/name
    if not path.is_file():
        r=requests.get(url,params=params,timeout=150)
        r.raise_for_status()
        path.write_bytes(r.content)
    return path


def table(name,sql):
    return pd.read_csv(acquire(name,NASA,dict(query=sql,format="csv")))


def furlan():
    d=acquire("furlan.tsv",VIZ,FURLAN)
    lines=[l for l in d.read_text(encoding="utf8",errors="replace").splitlines() if l.strip() and not l.startswith("#")]
    fields=[{k:v.strip() for k,v in r.items()} for r in csv.DictReader(lines,delimiter="\t")][2:]
    t=pd.DataFrame(fields)
    t["kepid"]=pd.to_numeric(t.KIC1,errors="coerce")
    for c in ["Sep","PA","e_Sep","e_PA","DKmag","DJmag","Dimag"]:
        t[c]=pd.to_numeric(t[c],errors="coerce")
    return t,hashlib.sha256("\n".join(lines).encode()).hexdigest()


def geometry():
    file=CACHE/"1087.json"
    if not file.is_file():
        cols=["program","detector","optical_element","productLevel","exposure_start_time","ra","dec"]
        q=MastMissions(mission="roman_wfi").query_criteria(program="1087",exposure_type="WFI_IMAGE",
                 optical_element="F146",select_cols=cols,limit=45000)
        file.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    rows=sorted(json.loads(file.read_text()),key=lambda r:r["fileSetName"])
    assert len(rows)==len({r["fileSetName"] for r in rows})<45000
    assert all("2" in r["productLevel"] and r["optical_element"]=="F146" for r in rows)
    digest=hashlib.sha256("\n".join(r["fileSetName"]+" "+r["s_region"] for r in rows).encode()).hexdigest()
    polygons=np.array([np.fromstring(r["s_region"].removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2) for r in rows])
    return rows,polygons,digest


def sphere(points):
    ra,dec=np.moveaxis(np.deg2rad(points),-1,0)
    return np.stack([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)],axis=-1)


def footprints(positions,polygons):
    corners=sphere(polygons)
    center=corners.mean(axis=1)
    center/=np.linalg.norm(center,axis=1)[:,None]
    radius=np.max(np.linalg.norm(corners-center[:,None,:],axis=2))
    sides=np.cross(corners,np.roll(corners,1,axis=1))
    sides/=np.linalg.norm(sides,axis=2)[:,:,None]
    sides*=np.sign(np.sum(sides*center[:,None,:],axis=2))[:,:,None]
    pts=sphere(positions)
    candidates=cKDTree(center).query_ball_point(pts,radius+.0001)
    for p,idx in zip(pts,candidates):
        distance=np.rad2deg(np.arcsin(np.min(sides[idx]@p,axis=1)))*3600
        yield sorted((j,float(d)) for j,d in zip(idx,distance) if d>=-10)


def write(t,name):
    t.to_csv(HERE/(name+".csv"),index=False,lineterminator="\n",float_format="%.10g")


def main():
    CACHE.mkdir(exist_ok=True,parents=True)
    koi=table("stars.csv",Q)
    f,ref=furlan()
    rows,poly,sha=geometry()
    hosts=koi.drop_duplicates("kepid").copy()
    hits=list(footprints(hosts[["ra","dec"]].to_numpy(),poly))
    hosts["inside"]=[sum(d>=0 for i,d in group) for group in hits]
    hosts["secure"]=[sum(d>5 for i,d in group) for group in hits]
    hosts["edge"]=[sum(-10<=d<=5 for i,d in group) for group in hits]
    near=f[f.Sep.between(1,2.5)]
    selected=set(near.kepid)|set(WREN)
    rows_out=[]
    for star,group in zip(hosts.itertuples(),hits):
        if star.kepid not in selected:
            continue
        for j,d in group:
            rows_out.append(dict(kepid=star.kepid,file=rows[j]["fileSetName"],
                            edge_arcsec=round(d,4),utc=rows[j]["exposure_start_time"]))
    write(pd.DataFrame(rows_out),"frames")
    known=near[["kepid","KOI","m_KOI","Sep","PA","e_Sep","e_PA","DKmag","DJmag","Dimag"]].copy()
    known["source"]="Furlan"
    added=pd.DataFrame([dict(kepid=k,source="Fung",Sep=s,DF146=c) for k,(s,c) in WREN.items()])
    allpairs=pd.concat([known,added],ignore_index=True)
    out=koi.merge(hosts[["kepid","inside","secure","edge"]],on="kepid").merge(allpairs,on="kepid")
    write(out,"population")
    info=dict(inputs=dict(nasa_query=Q,dr25_sha256=hashlib.sha256((CACHE/"stars.csv").read_bytes()).hexdigest(),
              vizier=FURLAN,furlan_sha256=ref,geometry_sha256=sha),counts=dict(kois=len(koi),targets=len(hosts),
              table8=len(f),in_annulus=len(near),files=len(rows)))
    for label,d in [("any",out),("confirmed",out[out.koi_disposition=="CONFIRMED"]),
                    ("candidates",out[out.koi_disposition=="CANDIDATE"]),("false",out[out.koi_disposition=="FALSE POSITIVE"])]:
        info[label]={}
        for rule,m in [("all",d),("one",d[d.inside>=1]),("two",d[d.secure>=2])]:
            info[label][rule]=dict(signals=m.kepoi_name.nunique(),targets=m.kepid.nunique(),
              pairs=len(m.drop_duplicates(["kepid","m_KOI","Sep"])),combinations=len(m))
    print(info["counts"])
    for k in ("any","confirmed","candidates","false"):
        print(k,info[k]["two"])
    (HERE/"census.json").write_text(json.dumps(info,indent=2)+"\n")


if __name__=="__main__":
    main()
