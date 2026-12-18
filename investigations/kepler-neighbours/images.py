"""Propagate every primary, check all detector edges, cache verified F146 stamps."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import sys
import time
import numpy as np
import pandas as pd
from census import HERE,CACHE,WREN,footprints,geometry,write

sys.path.insert(0,str(HERE.parents[1]/"scripts"))
from roman_cutout import RomanImage

STAMPS=CACHE/"roman"
SIDE=113
EPOCH=2026.8


def positions():
    g=pd.read_csv(HERE/"gaia.csv",dtype={"Source":str})
    p=pd.read_csv(HERE/"population.csv")
    d=p[p.koi_disposition=="CONFIRMED"].drop_duplicates("kepid")
    t=g.merge(d[["kepid","ra","dec","koi_kepmag","secure","inside"]],on="kepid")
    for field in ("pmRA","pmDE"):
        t[field+"_adopted"]=t[field].fillna(0)
    c=np.cos(np.deg2rad(t.dec))
    t["east00"]=(t.RA_ICRS-t.ra)*3600*c-.016*t.pmRA_adopted
    t["north00"]=(t.DE_ICRS-t.dec)*3600-.016*t.pmDE_adopted
    t["dist00"]=np.hypot(t.east00,t.north00)
    t["ra26"]=t.RA_ICRS+t.pmRA_adopted*(EPOCH-2016)/3.6e6/c
    t["dec26"]=t.DE_ICRS+t.pmDE_adopted*(EPOCH-2016)/3.6e6
    t=t.sort_values(["kepid","dist00"])
    t["primary"]=~t.kepid.duplicated()
    assert t.primary.sum()==len(d)
    return t


def targets():
    t=positions()
    write(t,"positions")
    rows,poly,_=geometry()
    pri=t[t.primary].copy()
    pri["priority"]=np.where(pri.kepid.isin(WREN),0,np.where(pri.secure>=2,1,2))
    pri=pri.sort_values(["priority","kepid"])
    nominal=pd.read_csv(HERE/"frames.csv")
    tasks=[]
    for r,hits in zip(pri.itertuples(),footprints(pri[["ra26","dec26"]].to_numpy(),poly)):
        old=nominal[nominal.kepid==r.kepid]
        now={rows[i]["fileSetName"]:round(d,4) for i,d in hits}
        for key in sorted(set(old.file)|set(now)):
            tasks.append(dict(kepid=r.kepid,file=key,ra=r.ra26,dec=r.dec26,
                            edge26=now.get(key),priority=r.priority))
    return tasks


def path_for(t):
    return STAMPS/f"{t['kepid']}_{t['file']}.npz"


def get(t):
    path=path_for(t)
    if path.exists():
        with np.load(path) as f:
            entry=json.loads(str(f["entry"]))
            assert all(entry[k]==v for k,v in t.items())
            for k in ("data","dq","err"):
                assert sha256(f[k].tobytes()).hexdigest()==entry["sha_"+k]
            return entry
    image=RomanImage(t["file"],1087)
    try:
        wcs=image.meta["wcs"]
        x,y=map(float,wcs.invert(t["ra"],t["dec"],with_bounding_box=False))
        _,_,h,w=image.planes["data"]
        x0=min(max(0,round(x)-SIDE//2),w-SIDE)
        y0=min(max(0,round(y)-SIDE//2),h-SIDE)
        rr,dd=wcs(np.array([x,x+1,x]),np.array([y,y,y+1]),with_bounding_box=False)
        j=np.array([(rr[1:]-rr[0])*np.cos(np.deg2rad(t["dec"])),dd[1:]-dd[0]])*3600
        planes={k:image.patch(k,x0,y0,SIDE) for k in ("data","dq","err")}
        entry=dict(**t,url=image.url,etag=image.etag,version=image.version,header=image.header_hash,
            utc=str(image.meta["exposure"]["start_time"]),x0=x0,y0=y0,x=x-x0,y=y-y0,
            xx=j[0,0],xy=j[0,1],yx=j[1,0],yy=j[1,1],side=SIDE,
            edge_pix=min(x+.5,y+.5,w-.5-x,h-.5-y),
            **{"sha_"+k:sha256(v.tobytes()).hexdigest() for k,v in planes.items()})
        temp=path.with_suffix(".partial.npz")
        np.savez_compressed(temp,entry=json.dumps(entry),**planes)
        temp.replace(path)
        return entry
    finally:
        image.close()


def retry(t):
    for attempt in range(3):
        try:
            return get(t)
        except Exception as e:
            if attempt==2:
                return dict(**t,error=str(e)[:150])
            time.sleep(2**attempt)


if __name__=="__main__":
    STAMPS.mkdir(parents=True,exist_ok=True)
    tasks=targets()
    write(pd.DataFrame(tasks),"requests")
    print("All buffered hits",len(tasks),flush=True)
    with ThreadPoolExecutor(6) as pool:
        results=[]
        for i,v in enumerate(pool.map(retry,tasks),1):
            results.append(v)
            if i in (1,6,18) or not i%50:
                print(i,"cached",sum("error" not in r for r in results),v.get("error",""),flush=True)
    write(pd.DataFrame(results),"images")
    errors=[r for r in results if "error" in r]
    print("Failures",len(errors),errors[:1])
    if errors:
        raise SystemExit(1)
