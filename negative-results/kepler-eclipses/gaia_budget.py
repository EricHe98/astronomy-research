"""Sensitivity of the paired Gaia colour statistic. Resample systems and Gaia observing groups."""
import json
import numpy as np
import pandas as pd
from basics import read,save,HERE,C,mad

N=16000
SEED=112402


def limits(y):
    a,b=np.quantile(y,[.025,.975])
    return dict(low=a,high=b)


def weights(q,blocks,rng):
    # Linearized delete-group resampling. Group ages are synchronized globally within
    # a common four-day interval. A whole local visit moves as one unit.
    stamp=(blocks.date/4).round().astype(int)
    days=np.unique(stamp)
    inf=np.zeros((len(days),len(q)))
    for j,k in enumerate(q.index):
        t=blocks[blocks.KIC==k]
        v=t.contrast.to_numpy()
        np.add.at(inf[:,j],np.searchsorted(days,stamp.loc[t.index]),-(v-v.mean())*np.sqrt((len(t)-1)/len(t)))
    out=np.empty((N,len(q)))
    for start in range(0,N,500):
        count=rng.multinomial(len(days),np.ones(len(days))/len(days),size=min(500,N-start))
        out[start:start+len(count)]=(count-1)@inf
    return out


def evaluate():
    q=read("gaia_colours").query("gate=='pass'").set_index("KIC")
    t=read("gaia_predictions")
    a=t[(t.model=="CK40")&(t["shift"]==0)].set_index("KIC")
    q["pred"]=a.contrast
    q["residual"]=q.contrast-q.pred
    q["smaller"]=q.contrast>0
    q["comparison"]=q.cond<=4
    q["model_min"]=t.groupby("KIC").contrast.min()
    q["model_max"]=t.groupby("KIC").contrast.max()
    rng=np.random.default_rng(SEED)
    h=read("gaia_omissions")
    b=weights(q,h,rng)
    floor=mad(q[q.group=="similar"].contrast.to_numpy())
    st=b.std(axis=0)
    delta=b+np.sqrt(np.maximum(0,floor**2-st**2))*rng.standard_normal(b.shape)
    q["floor"]=floor
    q["block_sd"]=st
    q["sd"]=delta.std(axis=0)
    q["sensitivity"]=q[["three","five","plus","minus"]].sub(q.contrast,axis=0).abs().max(axis=1)
    z=q.contrast.to_numpy()+delta
    q["lower"]=q.contrast-1.96*q.sd-q.sensitivity-.010
    q["upper"]=q.contrast+1.96*q.sd+q.sensitivity+.010
    save(q.reset_index(),"gaia_results")
    samples={}
    tests={}
    for group in ["unequal","similar","intermediate"]:
        ids=np.flatnonzero(q.group==group)
        take=rng.choice(ids,(N,len(ids)))
        samples[group]=np.median(z[np.arange(N)[:,None],take],axis=1)
    samples["excess"]=samples["unequal"]-samples["similar"]
    variants={"primary":q.contrast,"three":q.three,"five":q.five,"earlier":q.minus,"later":q.plus,
              "clean":q.contrast.where(q.clean),"precise_clock":q.contrast.where(q.clock_risk.eq(False)),
              "strict":q.strict.where(q.strict_gate=="pass"),"loose":q.loose.where(q.loose_gate=="pass"),
              "common":q.contrast.where(q.included),"previously_missing":q.contrast.where(~q.included),
              "condition":q.contrast.where(q.comparison),"stable_omission":q.contrast.where(q.worst_cond<8),
              "model_residual":q.residual}
    for key,y in variants.items():
        row={}
        for g in ("unequal","similar","intermediate"):
            v=y[q.group==g].dropna()
            row[g+"_n"]=len(v)
            row[g]=v.median()
            row[g+"_positive"]=int(sum(v>0))
        row["excess"]=row["unequal"]-row["similar"]
        tests[key]=row
    table=pd.DataFrame.from_dict(tests,orient="index")
    table.index.name="test"
    save(table.reset_index(),"gaia_stress")
    out=dict(seed=SEED,draws=N,comparison_scatter=floor)
    for key,arr in samples.items():
        p=table.at["primary",key]
        main=["three","five","earlier","later","clean","precise_clock","strict","loose","condition","stable_omission"]
        sub=table.loc[main].copy()
        # Very small sensitivity samples are listed separately, never used to shrink errors.
        sub=sub[(sub.unequal_n>=5)&(sub.similar_n>=8)]
        sensitivity=abs(sub[key]-p).max()
        bounds=limits(arr)
        common=.01 if key!="excess" else .02
        out[key]=dict(median=p,scatter=bounds,method=sensitivity,systematic=common,
            low=bounds["low"]-common-sensitivity,high=bounds["high"]+common+sensitivity)
    # Prediction inherits r and W1 uncertainties. Keep this challenge distinct from the main test.
    e=read("uncertainties").set_index("KIC")
    prev=read("pairs").set_index("KIC")
    for g in ("unequal","similar","intermediate"):
        ids=np.flatnonzero((q.group==g)&q.pred.notna())
        if not len(ids):
            continue
        old=q.index[ids]
        # First-order propagation, using the per-system model lever arm for the earlier difference.
        k=np.clip(abs(q.loc[old,"pred"]/prev.loc[old,"change"]),.25,1.25)
        sigma=(e.loc[old,"expanded_high"]-e.loc[old,"expanded_low"])/3.92*k
        y=z[:,ids]-q.loc[old,"pred"].to_numpy()-rng.standard_normal((N,len(ids)))*sigma.to_numpy()
        draws=np.median(y[np.arange(N)[:,None],rng.integers(len(ids),size=(N,len(ids)))],axis=1)
        outside=q.loc[old]
        predictions=[(outside.contrast-outside[c]).median() for c in ("pred","model_min","model_max")]
        out[g+"_residual"]=dict(n=len(ids),median=outside.residual.median(),approx=limits(draws),
              min_alternative=min(predictions),max_alternative=max(predictions))
    (HERE/"gaia_budget.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(table[["unequal_n","unequal","similar_n","similar","excess"]].round(4).to_string())
    print(out["unequal"],out["excess"],out["unequal_residual"])


if __name__=="__main__":
    evaluate()
