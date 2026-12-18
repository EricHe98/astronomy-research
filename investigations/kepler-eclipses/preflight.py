"""Kepler timing and coverage screen. Adapted from the program 1043 inventory at d400db6."""
import hashlib
import io
import json

import numpy as np
import pandas as pd
import requests
from astroquery.mast import MastMissions
from scipy.spatial import cKDTree

import astropy.units as u
from astropy.time import Time
from astropy import coordinates as ac
from villanova import fetch,C as CACHE,HERE

BANDS="F062 F087 F106 F129 F146 F158 F184 F213".split()
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def catalogue():
    f=CACHE/"kirk.tsv"
    if not f.exists():
        r=requests.get(VIZ,params={"-source":"J/AJ/151/68","-out.max":10000,"-out.all":1},timeout=90)
        r.raise_for_status()
        if "#Table\tJ_AJ_151_68_catalog:" not in r.text:
            raise ValueError("Missing Kirk catalogue")
        f.write_bytes(r.content)
    text=f.read_text(encoding="utf8").split("#Table")[1]
    lines=[v for v in text.splitlines() if v.strip() and not v.startswith("#")][1:]
    data=pd.read_csv(io.StringIO("\n".join([lines[0]]+lines[3:])),sep="\t",skipinitialspace=True)
    assert len(data)==2876
    return data,hashlib.sha256("\n".join(lines).encode()).hexdigest()


def band(el):
    f=CACHE/("1043-"+el+".json")
    if not f.exists():
        cols=["program","detector","optical_element","productLevel","exposure_start_time","ra","dec","exposure_time"]
        q=MastMissions(mission="roman_wfi").query_criteria(program="1043",optical_element=el,
            exposure_type="WFI_IMAGE",select_cols=cols,limit=9500)
        if len(q)==0 or len(q)>=9500:
            raise ValueError((el,len(q)))
        f.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    return pd.DataFrame(json.loads(f.read_text()))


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


def summary():
    CACHE.mkdir(exist_ok=True,parents=True)
    t,sha=catalogue()
    q=pd.concat([band(el) for el in BANDS],ignore_index=True).sort_values("fileSetName").reset_index(drop=True)
    assert q.fileSetName.is_unique and q.productLevel.str.contains("2").all()
    q["start"]=pd.to_datetime(q.exposure_start_time,format="ISO8601")
    a=q.sort_values("start").copy()
    q["block"]=1+(a.start.diff()>pd.Timedelta("6 hours")).cumsum()
    assert len(q)==18*(q.detector=="WFI01").sum()
    series=q[q.detector=="WFI01"].sort_values("start")
    output=[]
    for b,h in series.groupby("block"):
        output.append(dict(block=b,start=h.start.min().isoformat(),end=h.start.max().isoformat(),
            **{el:int(sum(h.optical_element==el)) for el in BANDS}))
    pd.DataFrame(output).to_csv(HERE/"1043_blocks.csv",index=False,lineterminator="\n")
    digest=hashlib.sha256("\n".join(q.fileSetName+" "+q.s_region+" "+q.exposure_start_time+" "+q.exposure_time).encode())
    audit=dict(kirk_sha256=sha,metadata_sha256=digest.hexdigest(),files=len(q),exposures=len(series),
                 time_blocks=len(output),utc_days=series.start.dt.date.nunique(),rows=len(t),kics=t.KIC.nunique())
    poly=np.array([np.fromstring(s.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2) for s in q.s_region])
    hits=list(footprints(t[["_RA","_DE"]].to_numpy(),poly))
    key=[int(k) for k,v in zip(t.KIC,hits) if v]
    d=fetch(key)
    assert len(d)==len(key)==29 and d.in_catalog.all() and d.KIC.is_unique
    d=d.set_index("KIC")
    records=[]
    windows=[]
    tm=Time(series.start.to_numpy(),format="datetime64",scale="utc")+series.exposure_time.astype(float).to_numpy()/2*u.s
    earth=ac.get_body_barycentric("earth",tm)
    for row,items in zip(t.to_dict("records"),hits):
        if not items:
            continue
        k=int(row["KIC"])
        r=d.loc[k]
        sky=ac.SkyCoord(row["_RA"],row["_DE"],unit="deg")
        bj=tm.tdb.jd+earth.dot(sky.cartesian).to_value(u.au)*499.004784/86400
        times=dict(zip(series.exposure_start_time,bj))
        z=q.iloc[[idx for idx,dist in items if dist>5]].copy()
        z["KIC"]=k
        z["bjd"]=z.exposure_start_time.map(times).astype(float)
        z["cycle"]=(z.bjd-2400000-r.epoch)/r.per
        z["phase"]=z.cycle%1
        z["sigma"]=np.hypot(r.epoch_err,z.cycle*r.per_err)/r.per
        result=dict(KIC=k,ra=row["_RA"],dec=row["_DE"],kep=row["Kpmag"],temperature=row["Teff"],
            depth_variation=row["DV"],period=r.per,morph=r.morph,blocks=z.block.nunique(),
            detectors=z.detector.nunique(),frames=len(z),sigma=z.sigma.median())
        for name,dep,width,cen in [("primary",r.pdepth,r.pwidth,0),("secondary",r.sdepth,r.swidth,r.sep)]:
            ok=dep>0 and width>0 and 0<=cen<1
            sep=abs((z.phase-cen+.5)%1-.5)
            z[name]=ok&(sep<width/2)
            z[name+"_safe"]=ok&(sep+2*z.sigma<width/2)
            result[name+"_depth"]=dep if ok else np.nan
            result[name+"_width"]=width if ok else np.nan
            result[name+"_min"]=sep.min() if ok else np.nan
            result[name+"_blocks"]=z[z[name]].block.nunique()
            result[name+"_safe"]=z[z[name+"_safe"]].block.nunique()
        z["outside"]=~z.primary&~z.secondary
        result["clean_blocks"]=z.groupby("block").outside.all().sum()
        records.append(result)
        windows.append(z[["KIC","fileSetName","block","optical_element","detector","bjd","phase","sigma",
                        "primary","primary_safe","secondary","secondary_safe"]])
    a=pd.DataFrame(records)
    a.to_csv(HERE/"coverage.csv",index=False,float_format="%.11g",lineterminator="\n")
    b=pd.concat(windows,ignore_index=True)
    b.to_csv(CACHE/"predicted.csv",index=False,float_format="%.13g",lineterminator="\n")
    audit.update(predicted=hashlib.sha256((CACHE/"predicted.csv").read_bytes()).hexdigest())
    (HERE/"inventory.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(a[["KIC","kep","period","blocks","sigma","primary_depth","primary_width","primary_blocks",
              "primary_safe","secondary_blocks","secondary_safe","clean_blocks"]].round(4).to_string(index=False))


if __name__=="__main__":
    summary()
