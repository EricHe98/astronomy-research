"""Fetch DR24 by the archived list of reference detections or its 1.5 arcsec cone."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time
import requests
import io
import numpy as np
import pandas as pd
from basics import HERE,C,read,sample,save

URL="https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def ids(a):
    f=C/f"{a.KIC}-ztf.csv"
    if not f.exists():
        return []
    d=pd.read_csv(f,dtype={"oid":str})
    dist=3600*np.hypot((d.ra-a.RA_ICRS)*np.cos(np.deg2rad(a.DE_ICRS)),d.dec-a.DE_ICRS)
    return sorted(d[dist<1.5].oid.to_list())


def load(a):
    path=C/f"lc-{a.KIC}.csv"
    if not path.exists():
        q=dict(COLLECTION="ztf_dr24",FORMAT="csv")
        objects=ids(a)
        if objects:
            q["ID"]=objects
        else:
            q["CIRCLE"]=f"{a.RA_ICRS:.9f} {a.DE_ICRS:.9f} {1.5/3600:.12f}"
        for attempt in range(4):
            try:
                r=requests.get(URL,params=q,timeout=(20,210))
                r.raise_for_status()
                if not r.text.startswith("oid,expid,"):
                    raise ValueError(r.text[:180])
                path.write_bytes(r.content)
                break
            except (requests.RequestException,ValueError) as err:
                if attempt==3:
                    print(a.KIC,str(err)[:180],flush=True)
                    return []
                time.sleep(3**attempt)
    raw=path.read_text()
    h=sha256("\n".join(sorted(raw.splitlines())).encode()).hexdigest()
    d=pd.read_csv(io.StringIO(raw),dtype={"oid":str})
    records=[dict(KIC=a.KIC,oid=oid,band=g.filtercode.iloc[0],n=len(g),clear=sum(g.catflags==0),
        lo=g.mjd.min(),hi=g.mjd.max(),sha=h) for oid,g in d.groupby("oid")]
    if not records:
        records=[dict(KIC=a.KIC,oid="",band="",n=0,clear=0,sha=h)]
    return records


def main():
    s=sample()
    s["order"]=s.group.map({"unequal":0,"field":1,"similar":2,"intermediate":3})
    s=s.sort_values(["order","KIC"])
    with ThreadPoolExecutor(3) as pool:
        t=pd.DataFrame([v for rows in pool.map(load,s.itertuples()) for v in rows])
    assert t.KIC.nunique()==len(s)
    t=t.sort_values(["KIC","oid"])
    save(t,"ztf_download")
    if (HERE/"objects.csv").exists():
        a=read("objects").merge(t,on=["KIC","oid"],how="outer",indicator=True)
        assert (a._merge=="both").sum()==len(read("objects"))
        print("Matched reference IDs",sum(a._merge=="both"),"Use released.py for public epoch counts")
    print(t.groupby("band")[["n","clear"]].sum())


if __name__=="__main__":
    main()
