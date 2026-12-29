"""Retrospective source morphology audit. Preserve every original result."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import time

import numpy as np
import pandas as pd
import pyarrow.fs as fs
import pyarrow.parquet as pq

from census import HERE,RR,unit
from november import match,write
from october import score,uncertainty
from october_catalogues import manifest,path
from october_match import read,locate

COLS=["is_extended","psf_gof","warning_flags"]
EXTRA=["x_psf","y_psf","x_centroid","y_centroid","aper04_flux","kron_flux","sharpness"]
DIR=RR/"shape"


def project(r):
    key=r["name"]
    loc=DIR/(key+".parquet")
    url=f'stpubdata/roman/public/{r["program"]}/L4/{key}_cat.parquet'
    cols=COLS+(EXTRA if key in example else [])
    if not loc.exists():
        for j in range(4):
            try:
                t=pq.read_table(url,columns=cols,filesystem=s3,pre_buffer=False)
                pq.write_table(t,loc)
                break
            except OSError:
                if j==3:
                    raise
                time.sleep(2**j)
    a=pq.read_table(loc).to_pandas()
    meta=pd.read_parquet(path(r),columns=["ra_psf","dec_psf"])
    assert len(a)==len(meta)
    valid=np.isfinite(meta.ra_psf)&np.isfinite(meta.dec_psf)
    a=a.loc[valid].reset_index(drop=True)
    data=read(r)
    j,d,ok,*_=locate(stars,data)
    ii=np.flatnonzero(ok)
    sub=a.iloc[j[ii]].copy()
    sub["ogle"]=x.ogle.to_numpy()[ii]
    sub["key"]=key
    sub["program"]=r["program"]
    sub["psf_flux"]=data[2][j[ii]]
    sub["sep"]=d[ii]
    digest=sha256()
    for col in cols:
        digest.update(a[col].to_numpy().astype("<f8").tobytes())
    return sub,dict(key=key,sha256=digest.hexdigest())


if __name__=="__main__":
    DIR.mkdir(exist_ok=True,parents=True)
    x=match()
    stars=unit(x.ra,x.dec)
    example={r["key"] for r in json.loads((HERE/"field.json").read_text())}
    s3=fs.S3FileSystem(anonymous=True,region="us-east-1",connect_timeout=15,request_timeout=60)
    tasks=sorted(manifest(),key=lambda r:r["name"])
    with ThreadPoolExecutor(4) as pool:
        chunks,checks=zip(*pool.map(project,tasks))
    t=pd.concat(chunks,ignore_index=True)
    write(pd.DataFrame(checks),"shape_hashes.csv")
    demo=t[(t.ogle=="OGLE-LMC-RRLYR-12302")&t.key.isin(example)]
    assert len(demo)==8
    write(demo,"shape_example.csv")
    by=t.groupby(["ogle","program"]).agg(n=("key","size"),extended=("is_extended","sum"),
           warnings=("warning_flags",lambda v:int((v!=0).sum())),median_gof=("psf_gof","median")).unstack()
    by.columns=[k+("_18" if v=="1041" else "_24") for k,v in by.columns]
    ledger=pd.read_csv(HERE/"october_ledger.csv").set_index("ogle").join(by)
    m=ledger[ledger.status=="usable"]
    assert np.all(m.n18==m.n_18) and np.all(m.n24==m.n_24)
    write(ledger[by.columns].reset_index(),"shape_ledger.csv")
    p=m[m.group=="primary"]
    err=abs(p.delta-p.offset-p.prediction)
    flags=(p.extended_18+p.extended_24)>0
    out={}
    for name,sel in [("all",np.ones(len(p),bool)),("any_extended",flags),("none_extended",~flags)]:
        v=p[sel]
        out[name]=dict(**score(v),above_03=int((err[sel]>.3).sum()),above_1=int((err[sel]>1).sum()),
                       median_gof18=float(v.median_gof_18.median()),median_gof24=float(v.median_gof_24.median()),
                       ci=uncertainty(v,"det18")["ci"])
        print(name,len(v),out[name]["above_03"],out[name]["above_1"],out[name]["gain"])
    (HERE/"shape.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
