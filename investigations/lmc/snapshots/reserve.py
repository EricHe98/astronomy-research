"""Score paired changes for the three test blocks. All quality gates in RESERVE.md."""
import json
import numpy as np
import pandas as pd

from census import HERE,RR
from november import design,mag,match,model,phase,sample,sun_delay,write
from october import rms,score,uncertainty

DATES=["2026-10-18","2026-10-24","2026-11-09","2026-11-10"]


def compare(arm,date,data,stars,x,members,anchor):
    minimum=1 if arm=="broad" else 2
    d=data[(data.arm==arm)&data.date.isin([DATES[0],date])]
    ref=d[d.idx>=len(x)].groupby(["idx","date"]).m.agg(["mean","size"])
    values=ref[ref["size"]>=minimum]["mean"].unstack()
    changes=values[date]-values[DATES[0]]
    targets=d[d.idx<len(x)]
    g={i:t for i,t in targets.groupby("idx")}
    t_all=np.sort(d.mjd.unique())
    dt=sun_delay(t_all)
    records=[]
    controls=[]
    for r in x.itertuples():
        out=dict(ogle=r.ogle,group=r.group,arm=arm,date=date,in_reduction=r.reason=="matched",
                 anchor_sep=anchor[r.Index],drift=r.formal_drift_cycles)
        records.append(out)
        if not r.n_1041 or not (r.n_1008 if date==DATES[1] else r.n_1006):
            out["status"]="outside"
            continue
        group=g.get(r.Index,targets.iloc[:0]).copy()
        sensor=r.sensor or (r.det_late[:5] if isinstance(r.det_late,str) else "")
        pred=model(stars,r.mode,sensor)
        t=group.mjd.to_numpy()
        ph=phase(r,t,dt[np.searchsorted(t_all,t)])
        group["pred"]=mag(1+design(ph,r.amplitude)@pred)
        group["flip"]=mag(1+design(ph+.5,r.amplitude)@pred)
        a=group[group.date==DATES[0]]
        b=group[group.date==date]
        refs=changes.reindex(members.get(r.ogle,[])).dropna()
        out.update(n18=len(a),nnew=len(b),nref=len(refs),omit=sensor or "none")
        if len(refs)>=10:
            offset=refs.median()
            out.update(offset=offset,local_rms=rms(refs-offset),
                       local_mad=1.4826*np.median(abs(refs-offset)))
            controls.extend([(r.ogle,i,y-offset) for i,y in refs.items()])
        lost=[]
        if arm=="locked" and not (anchor[r.Index]<=.25):
            lost.append("anchor")
        if len(a)<minimum:
            lost.append("oct18")
        if len(b)<minimum:
            lost.append("later")
        if len(refs)<10:
            lost.append("controls")
        out["status"]="+".join(lost) or "usable"
        if len(a)<minimum or len(b)<minimum:
            continue
        out.update(det18=a.detector.mode().iloc[0],det24=b.detector.mode().iloc[0],
                   m18=a.m.mean(),mnew=b.m.mean(),delta=b.m.mean()-a.m.mean(),
                   prediction=b.pred.mean()-a.pred.mean(),shifted=b.flip.mean()-a.flip.mean(),
                   formal=float(np.hypot(np.linalg.norm(a.se)/len(a),np.linalg.norm(b.se)/len(b))),
                   sep18=a.sep.median(),sepnew=b.sep.median())
    return pd.DataFrame(records),pd.DataFrame(controls,columns=["ogle","id","residual"])


def assess(tab,control):
    ok=tab[tab.status=="usable"]
    out={k:score(d) for k,d in ok.groupby("group")}
    p=ok[ok.group=="primary"]
    u=control[control.ogle.isin(p.ogle)].groupby("id").residual.median()
    out["controls"]=dict(n=len(u),rms=rms(u),robust=1.4826*float(np.median(abs(u-u.median()))),
                         p95_abs=float(np.quantile(abs(u),.95)),median_offset=float(p.offset.median()),
                         median_formal=float(p.formal.median()))
    out["unadjusted"]=score(p,False)
    for label,v in [("outside_reduction",~p.in_reduction),("in_reduction",p.in_reduction),
                    ("drift_low",p.drift<=.03),("drift_high",p.drift>.03)]:
        if v.any():
            out[label]=score(p[v])
    out["per_detector"]={k:score(v) for k,v in p.groupby("det18")}
    for col in ["det18","det24","omit"]:
        out[col]=uncertainty(p,col)
    out["checks"]=dict(count=len(p)>=50,detectors=p.det18.nunique()>=8,
        improvement=out["primary"]["gain"]>=.15,lower=out["det18"]["ci"][0][2]>0,
        unadjusted=out["unadjusted"]["gain"]>0,
        outside=out.get("outside_reduction",{}).get("gain",0)>0,
        controls=out["controls"]["rms"]<.08,
        deletion=min(v[2] for v in out["det18"]["delete"].values())>0)
    out["passes"]=all(out["checks"].values())
    return out


def main():
    stars,_=sample()
    x=match()
    members=json.loads((RR/"reserve_members.json").read_text())
    anchor=np.load(RR/"anchor.npy")
    data=pd.read_parquet(RR/"reserve.parquet")
    data["m"]=31.4+mag(data.flux.to_numpy())
    data["se"]=1.085736*data.err/data.flux
    out={}
    tabs=[]
    for date in DATES[1:]:
        entry=out[date]={}
        for arm in ["broad","locked"]:
            tab,ctrl=compare(arm,date,data,stars,x,members,anchor)
            result=entry[arm]=assess(tab,ctrl)
            print(date,arm,"refs",round(result["controls"]["rms"],4),
                  "n",result["primary"]["n"],"rms, gain",*[round(result["primary"][k],4)
                  for k in ["raw","corrected","gain"]],"failed",
                  [k for k,v in result["checks"].items() if not v],flush=True)
            tabs.append(tab)
        # Compare the same surviving stars. Count large residuals, retaining every outlier.
        a,b=[v[(v.status=="usable")&(v.group=="primary")].set_index("ogle") for v in tabs[-2:]]
        same=a.index.intersection(b.index)
        for arm,t in zip(["broad","locked"],[a,b]):
            z=t.loc[same]
            err=abs(z.delta-z.offset-z.prediction)
            entry[arm]["paired"]=dict(**score(z),over_03=int((err>.3).sum()),worst=float(err.max()))
        if date==DATES[1]:
            old=pd.read_csv(HERE/"october_ledger.csv").set_index("ogle").loc[a.index]
            assert np.allclose(old.delta,a.delta,atol=1e-7)
            assert np.allclose(old.prediction,a.prediction,atol=1e-7)
    out["reserved_pass"]=all(out[d]["locked"]["passes"] for d in DATES[2:])
    write(pd.concat(tabs,ignore_index=True),"reserve_ledger.csv")
    (HERE/"reserve.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
