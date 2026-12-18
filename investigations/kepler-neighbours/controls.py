"""Positive and negative controls for the transit-centroid geometry."""
import hashlib
import json
import numpy as np
import pandas as pd

from astrometry import DR25
from census import HERE,CACHE,acquire,table,write,Q

RV="select pl_name,hostname,pl_rvamp,pl_rvamperr1,pl_rvamperr2,pl_orbper,pl_bmassprov,pl_bmassj,pl_bmassjerr1,rv_flag,sy_kepmag,default_flag from ps where default_flag=1 and pl_name like 'Kepler-%' order by pl_name"
BASE="https://raw.githubusercontent.com/JeffLCoughlin/EphemMatch/9178ff30c5916d3459c63a222abf6f6f42cd713b/"
FRAMES={"oot":"dicco","kic":"dikco"}


def vectors(t):
    t=t.copy()
    for f,code in FRAMES.items():
        keys=[f"koi_{code}_m"+x for x in ("ra","dec","sky")]
        t[f+"_e"]=t[keys[0]]
        t[f+"_n"]=t[keys[1]]
        t[f+"_r"]=np.hypot(t[f+"_e"],t[f+"_n"])
        t[f+"_sig"]=t[[k+"_err" for k in keys]].max(axis=1,skipna=False)
    return t


def controls():
    z=table("stars.csv",Q).merge(table("offsets.csv",DR25),on=["kepid","kepoi_name"])
    z=vectors(z)
    z["tce"]=[f"{k:09d}-{int(n):02d}" if np.isfinite(n) else "" for k,n in zip(z.kepid,z.koi_tce_plnt_num)]
    rv=table("rv.csv",RV)
    v=z.merge(rv,left_on="kepler_name",right_on="pl_name")
    v=v[(v.pl_rvamp>5*v.pl_rvamperr1)&(v.pl_rvamp>5*v.pl_rvamperr2.abs())&(v.rv_flag==1)].copy()
    pop=pd.read_csv(HERE/"population.csv").query("koi_disposition=='CONFIRMED' and secure>=2")
    v["overlap"]=v.kepid.isin(pop.kepid)
    v["calibrate"]=(~v.overlap)&(v.koi_kepmag>=12)
    info={"rv_query":RV,"ephemeris":BASE,"empirical":{}}
    for f in FRAMES:
        # Uncorrected KIC distance includes motion and catalogue bias, conservatively.
        v[f+"_excess"]=v[f+"_r"]-3*v[f+"_sig"]
        host=v[v.calibrate].groupby("kepid")[f+"_excess"].max().dropna()
        floor=max(.10,host.quantile(.95)) if len(host) else .10
        info["empirical"][f]=dict(n=len(host),floor=floor,median_offset=v.loc[v.calibrate,f+"_r"].median())
        v[f+"_consistent"]=np.where(v[f+"_excess"].isna(),np.nan,(v[f+"_excess"]<=floor).astype(float))
    write(v,"rv_controls")
    p=acquire("Results-Final.txt",BASE+"Results-Final.txt",{})
    c=acquire("KIC-CCD-Params.txt",BASE+"KIC-CCD-Params.txt",{})
    m=pd.read_csv(p,comment="#",sep=r"\s+",header=None)
    ep=m[(m[11]=="Direct-PRF")&(m[12]==0)&(m[10]>3)&(m[5]<=12)].copy()
    ep.columns=["tce","child","parent_name","parent","ratio","distance","drow","dcol","kp_parent",
                "delta_kp","depth_ratio","mechanism","flag","period_sig","epoch_sig"]
    coord=pd.read_csv(c,sep="|",header=None,usecols=[1,2,3]).drop_duplicates(1).set_index(1)
    ep["pred_e"]=(ep.parent.map(coord[2])-ep.child.map(coord[2]))*54000*np.cos(np.deg2rad(ep.child.map(coord[3])))
    ep["pred_n"]=(ep.parent.map(coord[3])-ep.child.map(coord[3]))*3600
    ep["sep_check"]=np.hypot(ep.pred_e,ep.pred_n)-ep.distance
    u=ep.merge(z[z.tce!=""],on="tce",how="left",validate="one_to_one")
    assert (u.child==u.kepid.fillna(u.child)).all()
    for f in FRAMES:
        e,n=u[f+"_e"],u[f+"_n"]
        a,b=u.pred_e,u.pred_n
        frac=((e*a+n*b)/(a*a+b*b)).clip(.5,1) if f=="oot" else 1.
        u[f+"_de"]=e-frac*a
        u[f+"_dn"]=n-frac*b
        u[f+"_misfit"]=np.hypot(u[f+"_de"],u[f+"_dn"])
        own=((e*a+n*b)/(a*a+b*b)).clip(-.5,0) if f=="oot" else 0.
        u[f+"_own"]=np.hypot(e-own*a,n-own*b)
        u[f+"_limit"]=3*u[f+"_sig"]+info["empirical"][f]["floor"]+.10
        for col in ("misfit","own"):
            u[f+"_"+col+"_ok"]=np.where((u[f+"_"+col]+u[f+"_limit"]).isna(),np.nan,
                (u[f+"_"+col]<=u[f+"_limit"]).astype(float))
    write(u,"off_controls")
    info["hashes"]={file:hashlib.sha256((CACHE/file).read_bytes()).hexdigest()
             for file in ("rv.csv","offsets.csv","Results-Final.txt","KIC-CCD-Params.txt")}
    (HERE/"controls.json").write_text(json.dumps(info,indent=2)+"\n")
    print("RV",len(v),"calibrators",v.calibrate.sum(),info["empirical"])
    print("Off-axis",len(u),"KOIs",u.kepid.notna().sum(),"separation mismatch",u.sep_check.abs().max())
    print(u[[f+"_"+c+"_ok" for f in FRAMES for c in ("misfit","own")]].agg(["count","sum"]))


if __name__=="__main__":
    controls()
