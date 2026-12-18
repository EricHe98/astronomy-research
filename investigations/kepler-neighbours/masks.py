"""Compare full-core and centre-only quality masks on development and held-out Gaia pairs."""
import json
import numpy as np
import pandas as pd

from census import HERE,write
from detect import read,accepted

RNG=np.random.default_rng(120926)


def pairs(held):
    prefix="held_" if held else ""
    table="held_positions" if held else "gaia_check"
    g=pd.read_csv(HERE/(table+".csv"),dtype={"Source":str,"other":str})
    if held:
        g=g[g.eligible].rename(columns={"east":"pred_e","north":"pred_n","Gmag":"gmag","Source":"other"})
    else:
        g=g[g.eligible&(g.method=="roman")]
    peaks=read(prefix+"peaks")
    peaks=peaks[accepted(peaks,"main")]
    sources=read(prefix+"sources").query("rule=='main' and n>=2")
    out=[]
    for r in g.itertuples():
        t=sources[sources.kepid==r.kepid]
        result=dict(kepid=r.kepid,gaia=r.other,pred_e=r.pred_e,pred_n=r.pred_n,sep=r.sep,
                    gmag=r.gmag,held=held,matched=False,repeats=len(t))
        if len(t):
            d=np.hypot(t.east-r.pred_e,t.north-r.pred_n)
            v=t.loc[d.idxmin()]
            ids=v.files.split("+")
            pp=peaks[(peaks.kepid==r.kepid)&peaks.file.isin(ids)].copy()
            pp["dist"]=np.hypot(pp.east-v.east,pp.north-v.north)
            pp=pp[pp.dist<=.120001].sort_values("contrast",ascending=False).drop_duplicates("file")
            assert len(pp)==v.n
            result.update(matched=d.min()<=.50,error=d.min(),east=v.east,north=v.north,
                mask=bool(pp.core3_bad.max()>0),max_bad=pp.core3_bad.max(),block=v.detectors,
                n=v.n,group=v.group,span=v.span,ambiguous=int((d<=.5).sum())>1,files=v.files)
        out.append(result)
    return pd.DataFrame(out)


def distinct(t):
    return t.sort_values("error").drop_duplicates(["kepid","mask"],keep="last")


def delta(t):
    med=t.groupby("mask").error.median()
    return float(med.get(True,np.nan)-med.get(False,np.nan))


def interval(t,by):
    blocks=t[by].unique()
    z=RNG.integers(len(blocks),size=(4000,len(blocks)))
    m=[]
    for bad in (False,True):
        q=t[t["mask"]==bad]
        # Rows are the worst error per host per class. A sampled block contributes
        # all of its hosts; shared rows in different classes move together.
        grouped=q.groupby(by).error.apply(list).to_dict()
        v=[grouped.get(b,[]) for b in blocks]
        m.append(np.array([np.median(w) if (w:=[x for i in row for x in v[i]]) else np.nan for row in z]))
    return np.nanquantile(m[1]-m[0],[.025,.975]).tolist()


def summary(t):
    r=distinct(t[t.matched])
    result=dict(pairs=len(t),hosts=t.kepid.nunique(),matches=int(t.matched.sum()),
                ambiguous=int(t.loc[t.matched,"ambiguous"].sum()),delta=delta(r),
                host_interval=interval(r,"kepid"),detector_set_interval=interval(r,"block"))
    for label,bad in [("clear",False),("masked",True)]:
        u=r[r["mask"]==bad]
        result[label]=dict(pairs=int(((t["mask"]==bad)&t.matched).sum()),hosts=len(u),
                         median=u.error.median(),p95=u.error.quantile(.95),max=u.error.max(),
                         beyond_100=int((u.error>.10).sum()),median_span=u.span.median())
    subset=t[t.matched&(t.error<=.30)]
    result["tight"]=dict(n=len(subset),delta=delta(distinct(subset)))
    result["omit"]={b:delta(distinct(t[t.matched&~t.block.fillna("").str.contains(b)]))
                  for b in sorted(set("+".join(r.block).split("+")))}
    result["by_G"]=[]
    for lo in range(10,22):
        u=distinct(t[t.matched&(t.gmag>=lo)&(t.gmag<lo+1)])
        if u["mask"].nunique()==2:
            result["by_G"].append(dict(low=lo,clear=int((u["mask"]==False).sum()),
                                       masked=int((u["mask"]==True).sum()),delta=delta(u)))
    return result


if __name__=="__main__":
    data=pd.concat([pairs(False),pairs(True)],ignore_index=True)
    assert not (set(data[data.held].kepid)&set(data[~data.held].kepid))
    write(data,"masks")
    result={lab:summary(data[data.held==k]) for k,lab in enumerate(["development","held"])}
    # Serialize missing results as null, including unsupported sensitivity splits.
    out=json.loads(json.dumps(result),parse_constant=lambda s:None)
    (HERE/"masks.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    for name,v in out.items():
        print(name,{k:r for k,r in v.items() if k!="omit"})
