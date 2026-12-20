"""Inspect OGLE clock agreement in separate observing eras and bands."""
from hashlib import sha256
import io
import time
import numpy as np
import pandas as pd
from census import CACHE,save
from epochs import read
from optical import lookup
from ground_phase import score_series


def series(tag,band,star,expected=None):
    raw=lookup(tag,band,star).read_bytes()
    if expected is not None:
        assert sha256(raw).hexdigest()==expected
    if not raw.strip():
        return np.empty((3,0))
    a=np.loadtxt(io.BytesIO(raw),ndmin=2)
    assert a.shape[1]==3
    t,y,e=a.T
    if tag=="iii":
        assert t.max()<10000
        t=t+2450000
    assert (t>2450000).all() and (t<2462000).all()
    return t,y,e


def main():
    f=read("optical_files")
    x=read("verdicts")
    z=f.merge(x[["source_id","p3","current","ogle","iii"]],on="source_id",validate="many_to_one")
    assert len(z)==len(f)
    rows=[]
    years=[]
    start=time.monotonic()
    for i,r in enumerate(z.itertuples()):
        key=dict(source_id=r.source_id,release=r.release,band=r.band,star=r.star)
        assert r.star==(r.iii if r.release=="iii" else r.ogle)
        if not r.available:
            rows.append(dict(**key,reason="unavailable",observations=0,valid=0,years=0))
            continue
        t,y,e=series(r.release,r.band,r.star,r.sha256)
        result,details=score_series(t,y,e,r.p3,r.current)
        rows.append(dict(**key,**result))
        years.extend(dict(**key,**item) for item in details)
        if i%500==0:
            print(i,len(z),round(time.monotonic()-start,1),flush=True)
    w=pd.DataFrame(rows)
    h=pd.DataFrame(years)
    assert w.loc[w.reason.eq("measured"),"valid"].sum()==h.n.sum()
    assert w.loc[w.reason.eq("measured"),"years"].sum()==len(h)
    w=w.merge(x[["source_id","area","stable_ref","legacy","tier","wrong","core","factor_current","factor_third"]],
              on="source_id",validate="many_to_one")
    iv=w[(w.release=="iv")&w.valid.gt(0)].groupby("source_id")["first"].min()
    iii=w[(w.release=="iii")&w.valid.gt(0)].groupby("source_id")["last"].max()
    w["distinct"]=w.source_id.map(iii).lt(w.source_id.map(iv))
    assert w.source_id.map(iii).dropna().max()<w.source_id.map(iv).dropna().min()
    save(w,"optical_scores")
    # Per-season evidence is cached for full replay, with compact per-series
    # minimum and maximum year-deletion results in optical_scores.
    h.to_parquet(CACHE/"prediction_years.parquet",index=False)
    print(w.groupby(["release","area","band","reason"]).size().to_string())
    print(w[w.stable_ref&w.tier.eq(0)&w.distinct].groupby(["release","area","band","winner"],dropna=False).size().to_string())


if __name__=="__main__":
    main()
