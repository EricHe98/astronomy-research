"""Post-test completeness audit from the independent exposure inventory, including non-detections."""
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from basics import C,read,sample,save,bjd,centered
from metadata import get

IBE="https://irsa.ipac.caltech.edu/ibe/search/wise/neowiser/p1bm_frm"


def frame(a):
    par=dict(POS=f"{a.RA_ICRS},{a.DE_ICRS}",INTERSECT="COVERS",ct="csv")
    path=C/f"ibe-{a.KIC}.csv"
    raw=get(IBE,par,path,"mjd_obs")
    d=pd.read_csv(path,dtype={"scan_id":str})
    d=d[d.band==1].copy()
    d["obs"]=d.scan_id+"_"+d.frame_num.astype(str)
    assert d.obs.is_unique
    phot=pd.read_csv(C/f"{a.KIC}-neo-w1.csv",dtype={"obs":str})
    t=phot[phot.reason!="duplicate"]
    assert t.obs.is_unique
    z=d.merge(t[["obs","reason","mjd","err"]],on="obs",how="left",validate="one_to_one")
    z["phase"]=((bjd(z.mjd_obs+z.exptime/172800,a.RA_ICRS,a.DE_ICRS)-a.anchor)/a.p)%1
    z["found"]=z.reason.notna()
    z["used"]=z.reason=="keep"
    z["primary"]=abs(centered(z.phase))<=.05
    z["secondary"]=abs(centered(z.phase-.5))<=.05
    z["outside"]=~(z.primary|z.secondary)
    z["best"]=z.qual_frame==10
    first=dict(KIC=a.KIC,group=a.group,matched=sum(z.found),entries=len(t),frames=len(d),extras=sum(~t.obs.isin(z.obs)),
        sha256=sha256("\n".join(sorted(raw.splitlines())).encode()).hexdigest(),
        dt_seconds=86400*(z.mjd-z.mjd_obs).median(),err95=t[t.reason=="keep"].err.quantile(.95))
    records=[]
    for tag,v in [("all",z),("top",z[z.best])]:
        for loc in ("primary","secondary","outside"):
            w=v[v[loc]]
            records.append(dict(KIC=a.KIC,group=a.group,cut=tag,phase=loc,frames=len(w),
                             found=sum(w.found),used=sum(w.used),missing=sum(~w.found)))
    return first,records


def main():
    k=read("pairs").query("included")
    t=sample().merge(read("clocks")[["KIC","anchor","p"]],on="KIC")
    t=t[t.KIC.isin(k.KIC)].sort_values(["group","KIC"],ascending=False)
    with ThreadPoolExecutor(3) as pool:
        rows=list(pool.map(frame,t.itertuples()))
    h=pd.DataFrame([x[0] for x in rows])
    b=pd.DataFrame([a for x in rows for a in x[1]])
    save(h,"inventory_audit")
    save(b,"missing")
    print(h.groupby("group")[["frames","entries","matched","extras"]].sum())
    print(b[b.group=="unequal"].groupby(["cut","phase"])[["frames","found","used","missing"]].sum())
    print(h.dt_seconds.describe().round(4))


if __name__=="__main__":
    main()
