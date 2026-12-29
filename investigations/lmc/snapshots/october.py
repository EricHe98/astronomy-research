"""Independent October transfer test. Use observed changes, never a fitted October phase."""
import json
import numpy as np
import pandas as pd

from census import HERE, RR
from november import B, SEED, design, mag, match, model, phase, sample, sun_delay, write


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def score(d,adjust=True):
    y=d.delta-(d.offset if adjust else 0.)
    r=y-d.prediction
    raw=rms(y)
    return dict(n=len(d),detectors=d.det18.nunique(),raw=raw,corrected=rms(r),gain=1-rms(r)/raw,
                bias=float(r.mean()),predicted=rms(d.prediction),shifted=rms(y-d.shifted),
                improved=int((abs(r)<abs(y)).sum()),median_abs_raw=float(np.median(abs(y))),
                median_abs_corrected=float(np.median(abs(r))))


def uncertainty(d,key):
    # Point estimator for a fixed November recipe applied to new dates.
    tab=d.assign(a=(d.delta-d.offset)**2,b=(d.delta-d.offset-d.prediction)**2,n=1)
    totals=tab.groupby(key)[["a","b","n"]].sum()
    k=len(totals)
    count=np.random.default_rng(SEED).multinomial(k,np.full(k,1/k),size=B)
    sums=np.vstack([count,np.ones((k,k))-np.eye(k)])@totals.to_numpy()
    raw,corrected=np.sqrt(sums[:,:2]/sums[:,2:]).T
    values=np.column_stack([raw,corrected,1-corrected/raw])
    return dict(order=["raw","corrected","gain"],ci=np.percentile(values[:B],[2.5,97.5],axis=0).tolist(),
                delete={k:v.tolist() for k,v in zip(totals.index,values[B:])})


def assemble(stars):
    x=match()
    data=pd.read_parquet(RR/"matched.parquet")
    members=json.loads((RR/"members.json").read_text())
    data["m"]=31.4+mag(data.flux.to_numpy())
    data["se"]=1.085736*data.err/data.flux
    times=np.sort(data.mjd.unique())
    dt=sun_delay(times)
    ref=data[data.idx>=len(x)].groupby(["idx","program"]).m.mean().unstack()
    delta=ref["1008"]-ref["1041"]
    slots=data[data.idx<len(x)]
    groups={i:s for i,s in slots.groupby("idx")}
    ledger=[]
    controls=[]
    for row in x.itertuples():
        out=dict(ogle=row.ogle,group=row.group,drift=row.formal_drift_cycles,
                 in_reduction=row.reason=="matched",geometric18=row.n_1041,geometric24=row.n_1008)
        ledger.append(out)
        if not row.n_1041 or not row.n_1008:
            out["status"]="outside"
            continue
        g=groups.get(row.Index,slots.iloc[:0]).copy()
        s=row.sensor or (row.det_late[:5] if isinstance(row.det_late,str) else "")
        b=model(stars,row.mode,s)
        t=g.mjd.to_numpy()
        ph=phase(row,t,dt[np.searchsorted(times,t)])
        g["pred"]=mag(1+design(ph,row.amplitude)@b)
        g["flip"]=mag(1+design(ph+.5,row.amplitude)@b)
        first=g[g.program=="1041"]
        last=g[g.program=="1008"]
        match_ref=delta.reindex(members.get(row.ogle,[])).dropna()
        out.update(n18=len(first),n24=len(last),nref=len(match_ref),omit=s or "none")
        if len(match_ref)>=10:
            offset=match_ref.median()
            out.update(offset=offset,control_rms=rms(match_ref-offset),
                       control_robust=1.4826*np.median(abs(match_ref-offset)))
            for idx,z in match_ref.items():
                controls.append(dict(ogle=row.ogle,id=idx,change=z,residual=z-offset))
        if not len(first) or not len(last):
            out["status"]="missing_"+"+".join(label for group,label in [(first,"18"),(last,"24")] if not len(group))
            continue
        out.update(det18=first.detector.mode().iloc[0],det24=last.detector.mode().iloc[0],
                   sep18=first.sep.median(),sep24=last.sep.median(),
                   m18=first.m.mean(),m24=last.m.mean(),delta=last.m.mean()-first.m.mean(),
                   prediction=last.pred.mean()-first.pred.mean(),shifted=last.flip.mean()-first.flip.mean(),
                   formal=float(np.hypot(np.linalg.norm(first.se)/len(first),np.linalg.norm(last.se)/len(last))),
                   status="usable" if len(match_ref)>=10 else "no_controls")
    return pd.DataFrame(ledger),pd.DataFrame(controls)


def main():
    stars,_=sample()
    x,c=assemble(stars)
    write(x,"october_ledger.csv")
    print(x.status.value_counts().to_dict(),flush=True)
    d=x[x.status=="usable"]
    results={k:score(v) for k,v in d.groupby("group")}
    print({k:[v["n"],round(v["raw"],4),round(v["corrected"],4),round(v["gain"],4)] for k,v in results.items()})
    p=d[d.group=="primary"]
    for name,mask in [("outside_reduction",~p.in_reduction),("in_reduction",p.in_reduction),
                      ("drift_low",p.drift<=.03),("drift_high",p.drift>.03),
                      ("close",(p.sep18<.20)&(p.sep24<.20)),("at_least_two",(p.n18>=2)&(p.n24>=2))]:
        if mask.any():
            results[name]=score(p[mask])
    results["unadjusted"]=score(p,False)
    results["all_pairs"]=score(x[(x.group=="primary")&x.status.isin(["usable","no_controls"])],False)
    results["per_detector"]={k:score(d) for k,d in p.groupby("det18")}
    for key in ("det18","det24","omit"):
        results[key]=uncertainty(p,key)
    u=c[c.ogle.isin(p.ogle)].groupby("id").residual.median()
    results["controls"]=dict(distinct=len(u),rms=rms(u),robust=float(1.4826*np.median(abs(u-u.median()))),
                             p95_abs=float(np.quantile(abs(u),.95)),median_offset=float(p.offset.median()),
                             max_abs_offset=float(p.offset.abs().max()),median_formal=float(p.formal.median()))
    print("18 Oct interval",results["det18"]["ci"])
    for key in ["controls","outside_reduction","unadjusted"]:
        print(key,results.get(key))
    (HERE/"october.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
