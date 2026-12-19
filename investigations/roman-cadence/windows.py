"""Public observing inventory and OGLE positions. No flux time series or pixels."""
from pathlib import Path
from hashlib import sha256
from collections import Counter
import json
import numpy as np
import pandas as pd
import requests
from astroquery.mast import MastMissions
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
C=HERE.parents[1]/"data/cache/roman-cadence"
DURL="https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/dsct/"
CUT="2026-12-18T17:36:15.2370000"


def save(df,name):
    df.to_csv(HERE/(name+".csv"),index=False,float_format="%.12g",lineterminator="\n")


def read(name):
    return pd.read_csv(HERE/(name+".csv"))


def archive(full=False):
    C.mkdir(parents=True,exist_ok=True)
    dest=C/("geometry.json" if full else "wfi01.json")
    if not dest.exists():
        fields=["program","detector","optical_element","productLevel","exposure_start_time"]
        criteria=dict(program="1018") if full else dict(detector="WFI01")
        if not full:
            fields+=["ra","dec"]
        q=MastMissions(mission="roman_wfi").query_criteria(exposure_type="WFI_IMAGE",
            select_cols=fields,limit=99000,**criteria)
        assert 0<len(q)<99000
        dest.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    x=pd.DataFrame(json.loads(dest.read_text()))
    x=x[x.exposure_start_time<=CUT].sort_values("fileSetName").reset_index(drop=True)
    assert x.fileSetName.is_unique
    digest=sha256()
    for a in x.itertuples():
        for k in ["fileSetName","s_region","productLevel","exposure_start_time"]:
            digest.update((getattr(a,k)+"\n").encode())
    return x,digest.hexdigest()


def loadfile(name):
    f=C/("dsct-"+name)
    if not f.exists():
        r=requests.get(DURL+name,timeout=95)
        r.raise_for_status()
        if b"<html" in r.content[:300].lower():
            raise RuntimeError("unexpected catalogue response")
        f.write_bytes(r.content)
    return f


def degrees(s,h=False):
    a,b,c=[abs(float(p)) for p in s.split(":")]
    return (a+b/60+c/3600)*(-1 if s.startswith("-") else 1)*(15 if h else 1)


def ogle():
    lines=loadfile("ident.dat").read_text().splitlines()
    obs=loadfile("dsct.dat").read_text().splitlines()
    remarks={line.split()[0] for line in loadfile("remarks.txt").read_text().splitlines() if line.strip()}
    loc={k[0]:[k[1],degrees(k[2],True),degrees(k[3])] for k in (line.split() for line in lines)}
    def val(r):
        return np.nan if r.strip() in ("","-") else float(r)
    rows=[]
    for line in obs:
        k=line[:19]
        fields=[(22,27),(29,34),(37,46),(48,57),(60,69),(72,76),(105,114),(116,125),(128,137),(140,144)]
        rows.append([k,*loc[k],*[val(line[i-1:j]) for i,j in fields],k in remarks])
    t=pd.DataFrame(rows,columns="id type ra dec I V p e t amp p2 e2 t2 amp2 remark".split())
    t["ratio"]=np.minimum(t.p/t.p2,t.p2/t.p)
    assert len(t)==len(loc)==t.id.nunique()==15256
    assert (t.type=="multimode").equals(t.p2.notna())
    return t


def unit(ra,dec):
    a,b=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],axis=-1)


def footprint(t,meta):
    points=unit(t.ra,t.dec)
    tree=cKDTree(points)
    count=np.zeros((2,3,len(t)),int)
    det=np.zeros((2,len(t)),int)
    for r in meta.itertuples():
        if "4" not in r.productLevel.split(", "):
            continue
        v=np.fromstring(r.s_region.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2)
        sky=unit(*v.T)
        centre=sky.mean(axis=0)
        normal=np.cross(sky,np.roll(sky,-1,axis=0))
        normal/=np.linalg.norm(normal,axis=1)[:,None]
        normal*=np.sign(normal@centre)[:,None]
        idx=np.asarray(tree.query_ball_point(centre,np.max(np.linalg.norm(sky-centre,axis=1))+.0001),int)
        edge=np.rad2deg(np.arcsin((points[idx]@normal.T).min(axis=1)))*3600
        j=int(r.exposure_start_time[:10]!="2026-11-17")
        for k,margin in enumerate([-5,0,5]):
            use=idx[edge>margin]
            count[j,k,use]+=1
            if k==2:
                sca=int(r.detector[-2:])
                assert np.isin(det[j,use],[0,sca]).all()
                det[j,use]=sca
    t=t.copy()
    for j,tag in enumerate(["early","late"]):
        t[tag+"_near"],t[tag+"_inside"],t[tag]=count[j]
        t[tag+"_det"]=det[j]
    t["window"]=np.select([(t.early>=180)&(t.late>=540),t.late>=540,t.early>=180,
                           t.early+t.late>0,t.early_inside+t.late_inside>0],
                          ["both","late","early","partial","edge"],default="outside")
    return t[t.early_near+t.late_near>0].sort_values("id")


def main():
    x,h=archive()
    x["l4"]=x.productLevel.str.contains("4")
    x["time"]=pd.to_datetime(x.exposure_start_time,format="ISO8601")
    blocks=[]
    for (p,f),g in x.sort_values("time").groupby(["program","optical_element"]):
        for _,v in g.groupby((g.time.diff()>pd.Timedelta(hours=6)).cumsum()):
            beg,end=v.time.min(),v.time.max()
            blocks.append(dict(program=p,band=f,begin=beg.isoformat(),end=end.isoformat(),
                n=len(v),level4=int(v.l4.sum()),hours=(end-beg).total_seconds()/3600,
                min_ra=v.ra.astype(float).min(),max_ra=v.ra.astype(float).max(),
                min_dec=v.dec.astype(float).min(),max_dec=v.dec.astype(float).max()))
    save(pd.DataFrame(blocks),"blocks")
    a,fingerprint=archive(True)
    assert len(a)==15570 and len(x)==15235
    assert set(a[a.detector=="WFI01"].fileSetName)==set(x[x.program=="1018"].fileSetName)
    t=ogle()
    v=footprint(t,a)
    save(v,"targets")
    info=dict(cut_utc=CUT,wfi01=len(x),programs=x.program.nunique(),wfi01_l4=int(x.l4.sum()),
              wfi01_hash=h,program1018=len(a),program1018_hash=fingerprint,
              catalog={k:sha256(loadfile(k).read_bytes()).hexdigest() for k in ["ident.dat","dsct.dat","remarks.txt"]},
              full_counts=t.type.value_counts().to_dict())
    (HERE/"inventory.json").write_text(json.dumps(info,indent=2)+"\n")
    print(info)
    print(pd.crosstab(v.type,v.window).to_string())
    print(pd.crosstab(v.early,v.late).to_string())


if __name__=="__main__":
    main()
