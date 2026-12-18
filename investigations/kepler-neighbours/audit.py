"""Audit competing sources, sensitivity, known eclipse controls and physical scales."""
import json
from hashlib import sha256
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fclusterdata

from census import CACHE,HERE,WREN,write,acquire
from compare import coords,rot,nearest,bootstrap
from controls import BASE
from detect import read

def unique(j):
    # Several local maxima can converge to exactly the same broad J source.
    # Keep the strongest fit within a complete-linkage diameter of one UKIRT pixel.
    if len(j)<2:
        return j
    groups=fclusterdata(coords(j),.20,criterion="distance",method="complete")
    return j.loc[j.groupby(groups).contrast.idxmax()]


def jcheck():
    p=read("population").query("koi_disposition=='CONFIRMED' and secure>=2")
    p=p.drop_duplicates(["kepid","m_KOI","Sep"])
    j=read("j_peaks").query("accepted")
    f=read("j_fields").set_index("kepid")
    rows=[]
    new=read("six").query("rule=='main' and match==True").set_index("kepid")
    for r in p.itertuples():
        if r.kepid in WREN:
            u=new.loc[r.kepid]
            v=np.array([[u.east,u.north],[u.fixed_e,u.fixed_n]])
        else:
            v=r.Sep*np.array([[np.sin(np.deg2rad(r.PA)),np.cos(np.deg2rad(r.PA))]])
        h=f.loc[r.kepid]
        for method in ("moffat","rotation"):
            t=unique(j[(j.kepid==r.kepid)&(j.method==method)])
            for angle in range(0,360,30):
                pred=rot(v,angle)
                dist=np.linalg.norm(coords(t)[:,None,:]-pred[None,:,:],axis=2).min(axis=1)
                a=dict(kepid=r.kepid,letter=r.m_KOI,source=r.source,method=method,angle=angle,
                       date=h.date,seeing=h.seeing,available=pd.notna(h.epoch),sep=r.Sep,
                       dj=r.DJmag,n=int(sum(dist<=.30)),hit=bool(any(dist<=.30)))
                if len(dist):
                    b=t.iloc[np.argmin(dist)]
                    a.update(error=min(dist),east=b.east,north=b.north,contrast=b.contrast,width=b.width)
                rows.append(a)
    t=pd.DataFrame(rows)
    write(t,"j_tests")
    val=t[(t.angle==0)&(t.method=="moffat")&t.available]
    print("J match",val.groupby("source").hit.agg(["sum","count"]))
    print("J contrast check",val.groupby(pd.cut(val.dj,[0,2,4,9])).hit.agg(["sum","count"]))
    control=t[(t.source=="Furlan")&(t.angle>0)&(t.method=="moffat")&t.available]
    print("J rotated",control.hit.sum(),len(control),bootstrap(control,"hit","kepid"),bootstrap(control,"hit","date"))
    print(t[(t.angle==0)&(t.source=="Fung")][["kepid","method","n","error","east","north","contrast","width"]].round(3).to_string(index=False))
    return t


def flags():
    d=read("off_controls")
    path=acquire("TCEInput.txt",BASE+"TCEInput.txt",{})
    t=pd.read_csv(path,sep=r"\s+",header=None)
    t.columns=["tce","kic","period","epoch","duration","depth"]
    u=d.merge(t,on="tce",how="left",validate="one_to_one")
    u["period_ratio"]=u.koi_period/u.period
    u["alias"]=np.where(u.period_ratio.isna(),np.nan,(abs(u.period_ratio-1)>.001).astype(float))
    u["source_fraction"]=1/(1+10**(.4*(u.kp_parent-u.koi_kepmag)))
    u["depth_over_fraction"]=u.koi_depth*1e-6/u.source_fraction
    v=u[["oot_own_ok","kic_own_ok","oot_misfit_ok","kic_misfit_ok"]]
    u["both"]=v.notna().all(axis=1)
    u["apparent_reversal"]=(u.oot_own_ok*u.kic_own_ok==1)&(u.oot_misfit_ok+u.kic_misfit_ok==0)
    write(u[["tce","kepoi_name","period","koi_period","period_ratio","alias","koi_depth","depth",
             "source_fraction","depth_over_fraction","both","apparent_reversal"]],"eclipse_audit")
    print("TCEInput SHA256",sha256(path.read_bytes()).hexdigest())
    print("period discrepancies",u.alias.sum(),"of",u.alias.count())
    print("apparent reversals",u.loc[u.apparent_reversal,["kepoi_name","depth_over_fraction"]])


def scales(t):
    s=read("six").query("rule=='main' and match==True")
    a=read("physical").query("kepid in @WREN").merge(s,on="kepid")
    prior=read("population").query("source=='Fung'")
    a=a.merge(prior[["kepoi_name","DF146","koi_kepmag"]],on="kepoi_name")
    floor=json.loads((HERE/"comparison.json").read_text())["roman"]["p95"]
    a["projected_au"]=a.sy_dist*a.sep
    a["scale_low"]=(a.sy_dist+a.sy_disterr2)*(a.sep-floor)
    a["scale_high"]=(a.sy_dist+a.sy_disterr1)*(a.sep+floor)
    a["f146_inflation_pct"]=100*(np.sqrt(1+10**(-.4*a.DF146))-1)
    a["optical_limit_mag"]=a.kp_ceiling+a.koi_kepmag
    keep=["kepid","kepler_name","sep","DF146","projected_au","scale_low","scale_high",
        "f146_inflation_pct","kp_ceiling","optical_limit_mag","sy_dist","sy_disterr1","sy_disterr2"]
    write(a[keep],"scales")
    print(a[keep[:8]].round(2).to_string(index=False))


if __name__=="__main__":
    t=jcheck()
    flags()
    scales(t)
