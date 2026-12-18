"""Independent astrometric control cohort. No planet claim for any object selected here."""
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from astrometry import get
from census import HERE,CACHE,geometry,footprints,write
from detect import read,measure,clusters,accepted
from images import retry,path_for,STAMPS


def prepare():
    p=read("population")
    used=set(p[p.koi_disposition=="CONFIRMED"].kepid)
    d=p[(~p.kepid.isin(used))&(p.secure>=2)].drop_duplicates("kepid")
    print("Independent fields",len(d),flush=True)
    with ThreadPoolExecutor(4) as pool:
        outputs=list(pool.map(get,d.itertuples()))
    write(pd.DataFrame([s for l,_ in outputs for s in l]),"held_gaia")
    write(pd.DataFrame([r for _,r in outputs]),"held_cones")
    g=pd.read_csv(HERE/"held_gaia.csv",dtype={"Source":str})
    t=g.merge(d[["kepid","ra","dec","koi_kepmag"]],on="kepid")
    c=np.cos(np.deg2rad(t.dec))
    t["dist00"]=np.hypot((t.RA_ICRS-t.ra)*3600*c-.016*t.pmRA.fillna(0),
                         (t.DE_ICRS-t.dec)*3600-.016*t.pmDE.fillna(0))
    t["ra26"]=t.RA_ICRS+t.pmRA*.0108/3600/c
    t["dec26"]=t.DE_ICRS+t.pmDE*.0108/3600
    t=t.sort_values(["kepid","dist00"])
    pri=t.drop_duplicates("kepid").set_index("kepid")
    t["east"]=(t.ra26-t.kepid.map(pri.ra26))*3600*c
    t["north"]=(t.dec26-t.kepid.map(pri.dec26))*3600
    t["sep"]=np.hypot(t.east,t.north)
    t["eligible"]=t.sep.between(1,2.5)&(t.kepid.map(pri.dist00)<1)
    write(t,"held_positions")
    pri=pri.loc[t[t.eligible].kepid.unique()].reset_index()
    rows,poly,_=geometry()
    tasks=[]
    for star,hits in zip(pri.itertuples(),footprints(pri[["ra26","dec26"]].to_numpy(),poly)):
        for i,distance in hits:
            tasks.append(dict(kepid=star.kepid,ra=star.ra26,dec=star.dec26,
                              file=rows[i]["fileSetName"],edge26=round(distance,4),priority=3))
    write(pd.DataFrame(tasks),"held_requests")
    print(len(pri),"eligible systems",t.eligible.sum(),"pairs",len(tasks),"files")
    return tasks


if __name__=="__main__":
    tasks=prepare()
    if "--pixels" in sys.argv:
        with ThreadPoolExecutor(6) as pool:
            rows=[]
            for i,row in enumerate(pool.map(retry,tasks),1):
                rows.append(row)
                if not i%50:
                    print(i,"downloads",flush=True)
        write(pd.DataFrame(rows),"held_images")
        if any("error" in r for r in rows):
            raise SystemExit("Check held_images.csv and retry missing stamps")
        peaks,meta=[],[]
        for task in tasks:
            a,b=measure(path_for(task))
            peaks.extend(a)
            meta.append(b)
        write(pd.DataFrame(meta),"held_quality")
        p=pd.DataFrame(peaks)
        p["exposure"]=p.file.str.split("_wfi").str[0]
        write(p,"held_peaks")
        write(pd.DataFrame(clusters(p,"main")),"held_sources")
