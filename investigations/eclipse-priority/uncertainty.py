"""Paired space and time uncertainty, at the level of a field or a date range.

No exposure-level resampling. The same temporal multiplicities apply across
all stars in a region. Each reprocessed measurement moves with its original.
"""
from hashlib import sha256
import numpy as np
import pandas as pd
from epochs import read
from census import CACHE,save
from scores import START
from policy import groups,ordered,payout,measures,BUDGETS

DRAWS=5000
SEED=26061219


class Terms:
    """Exact OLS sufficient statistics by time block and source."""
    def __init__(self,df,terms,days):
        ix=pd.Index(df.source_id).get_indexer(terms.source_id)
        hit=ix>=0
        v=terms.loc[hit]
        block=np.floor((v.t.to_numpy()-START)/days).astype(int)
        self.labels,j=np.unique(block,return_inverse=True)
        self.k=len(self.labels)
        self.n=len(df)
        cell=j*self.n+ix[hit]
        x,y,z=[v[k].to_numpy() for k in ["x","y","z"]]
        values=[np.ones_like(x),x,x*x,y,z,x*y,x*z]
        stats=np.stack([np.bincount(cell,weights=a,minlength=self.k*self.n)
                        for a in values],axis=1).reshape(self.k,self.n,7)
        self.matrix=stats.reshape(self.k,-1)
        self.present=(stats[:,:,0]>0).astype(float)
        assert (self.present.sum(axis=0)>=2).all()

    def fit(self,weights,minimum=2):
        value=(weights @ self.matrix).reshape(len(weights),self.n,7)
        n,x,xx,y,z,xy,xz=np.moveaxis(value,2,0)
        active=(weights>0).astype(float)@self.present
        mean=x/np.maximum(n,1)
        s=xx-x*mean
        valid=(active>=minimum)&(s>1.e-12)
        return (np.divide(xy-mean*y,s,where=valid,out=np.full_like(s,np.nan)),
                np.divide(xz-mean*z,s,where=valid,out=np.full_like(s,np.nan)))

    def full(self):
        return np.ones((1,self.k))

    def sample(self,rng,n):
        return rng.multinomial(self.k,np.full(self.k,1/self.k),size=n).astype(float)


def refit(old,new,w1,w2,minimum=2):
    b3,b4=old.fit(w1,minimum)
    b=new.fit(w2,minimum)[0]
    ratio=np.divide(b4,b3,where=np.abs(b3)>1.e-12,out=np.full_like(b3,np.nan))
    return b,np.abs(1-ratio)


def calculate(df,b,change,weight,budgets=BUDGETS):
    ok=np.isfinite(b)&np.isfinite(change)
    out=payout(ordered(df,b,change),weight*ok,df.wrong.to_numpy(bool),budgets)
    out["retained"]=ok.sum(axis=1)
    out["later_missing"]=(~np.isfinite(b)).sum(axis=1)
    out["ratio_missing"]=(~np.isfinite(change)).sum(axis=1)
    return pd.DataFrame(out)


def dry_run(df,old,new):
    b,change=refit(old,new,old.full(),new.full())
    np.testing.assert_allclose(b[0],df.later,rtol=1.e-7,atol=1.e-8)
    np.testing.assert_allclose(change[0],df.instability,rtol=1.e-7,atol=1.e-8)
    a=calculate(df,b,change,np.ones_like(b,dtype=int))
    direct=calculate(df,df.later.to_numpy()[None,:],df.instability.to_numpy()[None,:],
                     np.ones_like(b,dtype=int))
    pd.testing.assert_frame_equal(a,direct)
    return a


def deletes(df,old,new):
    """Omit each occupied half-year. Record any deletion lacking a complete fit."""
    rows=[]
    for name,terms in [("shared",old),("later",new)]:
        for j,label in enumerate(terms.labels):
            x,y=old.full(),new.full()
            (x if name=="shared" else y)[0,j]=0
            b,c=refit(old,new,x,y,minimum=1)
            counts=calculate(df,b,c,np.ones_like(b,dtype=int),[25])
            info=counts.iloc[0].to_dict()
            values=measures({k:v.to_numpy() for k,v in counts.items()},25)
            rows.append(dict(epoch=name,block=label,start_bjd_tcb=START+2455197.5+180*label,
                             complete=int(info["retained"])==len(df),**info,
                             **{k:v[0] for k,v in values.items()}))
    return pd.DataFrame(rows)


def simulate(df,old,new,days,area,draws):
    rng=np.random.default_rng(np.random.SeedSequence([SEED,int(area=="smc"),days]))
    cells=groups(df)
    ng=int(cells.max()+1)
    modes=["crossed","time"]+(["sky"] if days==90 else [])
    records={k:[] for k in modes}
    loss_b=np.zeros(len(df),dtype=int)
    loss_c=loss_b.copy()
    for i in range(0,draws,64):
        n=min(draws-i,64)
        sky=rng.multinomial(ng,np.full(ng,1/ng),size=n)[:,cells]
        b,c=refit(old,new,old.sample(rng,n),new.sample(rng,n))
        loss_b+=(~np.isfinite(b)).sum(axis=0)
        loss_c+=(~np.isfinite(c)).sum(axis=0)
        records["crossed"].append(calculate(df,b,c,sky))
        records["time"].append(calculate(df,b,c,np.ones_like(sky)))
        if "sky" in records:
            shape=sky.shape
            records["sky"].append(calculate(df,np.broadcast_to(df.later.to_numpy(),shape),
                                            np.broadcast_to(df.instability.to_numpy(),shape),sky))
    fail=pd.DataFrame(dict(source_id=df.source_id.to_numpy(),area=area,days=days,
                           draws=draws,no_later=loss_b,no_ratio=loss_c))
    return {name:pd.concat(q,ignore_index=True) for name,q in records.items()},fail


def summarize(frame,point,area,days,mode,n):
    d={k:v.to_numpy() for k,v in frame.items()}
    p={k:v.to_numpy() for k,v in point.items()}
    key=dict(area=area,days=days,mode=mode)
    rows=[]
    for cost in BUDGETS:
        estimate=measures(p,cost)
        for metric,v in measures(d,cost).items():
            finite=v[np.isfinite(v)]
            q=np.quantile(finite,[.0125,.025,.5,.975,.9875]) if len(finite) else np.full(5,np.nan)
            rows.append(dict(**key,cost=cost,metric=metric,point=estimate[metric][0],valid=len(finite),
                             low_one=q[0],low=q[1],median=q[2],high=q[3],high_one=q[4]))
    audit=dict(**key,stars=n,draws=len(frame),kept75=np.mean(d["retained"]>=.75*n),
               median_retained=np.median(d["retained"]),min_retained=d["retained"].min(),
               median_n=np.median(d["n"]),min_n=d["n"].min(),max_n=d["n"].max(),
               median_disputes=np.median(d["disputes"]),zero_checks=np.sum(d["slots_25"]==0),
               zero_disputes=np.sum(d["disputes"]==0),
               sha256=sha256(frame.to_csv(index=False,lineterminator="\n").encode()).hexdigest())
    return rows,audit


def decision(df,area,intervals,summary,omissions):
    lmc=area=="lmc"
    n=len(df)
    events=int(df.wrong.sum())
    cells=len(np.unique(groups(df)))
    info=dict(area=area,n=n,disputes=events,spatial_cells=cells,
              enough_cases=n>=(400 if lmc else 160),
              enough_disagreements=events>=(40 if lmc else 20),enough_cells=cells>=8)
    main=summary[(summary.area==area)&(summary["mode"]=="crossed")]
    assert set(main.days)=={45,90,180}
    info["min_kept75"]=main.kept75.min()
    info["retention_ok"]=info["min_kept75"]>=.90
    info["no_empty_lists"]=main.zero_checks.eq(0).all()
    info["deletions_total"]=len(omissions)
    info["deletions_full"]=int(omissions.complete.sum())
    info["both_epochs_tested"]=set(omissions.loc[omissions.complete,"epoch"])=={"later","shared"}
    checks=["enough_cases","enough_disagreements","enough_cells","retention_ok",
            "no_empty_lists","both_epochs_tested"]
    for method in ["rank","stability"]:
        field="later_vs_"+method
        q=intervals[(intervals.area==area)&(intervals.cost==25)&
                    (intervals["mode"]=="crossed")&(intervals.metric==field)]
        assert len(q)==3 and np.ptp(q.point.to_numpy())<1.e-12
        info[field]=q.point.iloc[0]
        info[field+"_low"]=q.low.min()
        info[field+"_high"]=q.high.max()
        info[field+"_one"]=q.low_one.min()
        info[field+"_delete"]=omissions.loc[omissions.complete,field].min()
        info[field+"_all_available"]=omissions[field].min()
        for test,ok in [("size",info[field]>=.05-1.e-12),("lower",info[field+"_one"]>0),
                        ("omitted",info[field+"_delete"]>0)]:
            key=field+"_"+test+"_ok"
            info[key]=bool(ok)
            checks.append(key)
    info["region_pass"]=all(info[k] for k in checks)
    info["failed"]="|".join(k for k in checks if not info[k]) or "none"
    return info


def main():
    roster=read("verdicts")
    terms=[pd.read_parquet(CACHE/(k+"_terms.parquet")) for k in ("old","new")]
    intervals=[]
    retention=[]
    failures=[]
    omissions=[]
    decisions=[]
    for area in ("lmc","smc"):
        df=roster[(roster.area==area)&roster.core].sort_values("source_id").reset_index(drop=True)
        assert len(df)>0 and df.wrong.notna().all() and df.eligible.all()
        for days in (45,90,180):
            old,new=[Terms(df,t,days) for t in terms]
            point=dry_run(df,old,new)
            print(area,days,len(df),old.k,new.k,flush=True)
            records,fail=simulate(df,old,new,days,area,DRAWS)
            failures.append(fail)
            for mode,frame in records.items():
                frame.to_parquet(CACHE/f"draws_{area}_{days}_{mode}.parquet",index=False)
                stats,audit=summarize(frame,point,area,days,mode,len(df))
                audit.update(spatial_cells=len(np.unique(groups(df))),shared_blocks=old.k,later_blocks=new.k)
                intervals.extend(stats)
                retention.append(audit)
            if days==180:
                omitted=deletes(df,old,new).assign(area=area)
                omissions.append(omitted)
                result=decision(df,area,pd.DataFrame(intervals),pd.DataFrame(retention),omitted)
                decisions.append(result)
                print(result,flush=True)
    d=pd.DataFrame(decisions)
    d["joint_pass"]=bool(d.region_pass.all())
    save(d,"decision")
    save(pd.DataFrame(intervals),"intervals")
    save(pd.DataFrame(retention),"resampling")
    save(pd.concat(failures,ignore_index=True),"attrition")
    save(pd.concat(omissions,ignore_index=True),"deletions")


if __name__=="__main__":
    main()
