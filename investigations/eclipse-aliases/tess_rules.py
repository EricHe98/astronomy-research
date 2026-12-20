"""Implement the numerical gates in the pre-measurement plan, in both directions."""
import argparse
import numpy as np
import pandas as pd
from cutouts import read
from census import save

N=5000
SEED=878241


def repeated_median(x,w):
    """Median of rows repeated with nonnegative integer weights in each draw."""
    order=np.argsort(x)
    mass=np.cumsum(w[:,order],axis=1)
    n=mass[:,-1]
    assert n.min()>0
    i=(mass<=((n-1)//2)[:,None]).sum(axis=1)
    j=(mass<=(n//2)[:,None]).sum(axis=1)
    return .5*(x[order[i]]+x[order[j]])


def coverage(t):
    return len(t)>=4 and t.year.nunique()>=2 and t.detector.nunique()>=2


def contrast(t,trial):
    opponent="B" if trial=="A" else "A"
    a=t[trial+"_amplitude"]
    b=t[opponent+"_amplitude"]
    v=pd.DataFrame(dict(delta=a-b,amplitude=a,rival=b,ratio=a/b,snr=t[trial+"_snr"],
                       center=t[trial+"_center"]-t[opponent+"_center"],offset=t[trial+"_offset"],
                       east=t[trial+"_east"],north=t[trial+"_north"]))
    return v


def rule(key,t,trial):
    r=contrast(t,trial)
    summary=dict(key,trial=trial,usable=len(t),years=t.year.nunique(),detectors=t.detector.nunique())
    if not len(t):
        return dict(summary,passes=False,failures="no sectors"),[],[]
    fields=list(r)
    summary.update(r.median().to_dict())
    summary.update(above_two=int(r.ratio.gt(2).sum()),position_count=int(r.offset.le(.6).sum()))
    reps=[]
    drops=[]
    rng=np.random.default_rng(SEED)
    lower=[]
    upper=[]
    spread=[]
    for level in ["sector","year","detector"]:
        labels,index=np.unique(t[level].to_numpy(),return_inverse=True)
        n=len(labels)
        weights=rng.multinomial(n,np.full(n,1/n),size=N)[:,index]
        boot={name:repeated_median(r[name].to_numpy(),weights) for name in fields}
        radius=np.hypot(boot["east"]-summary["east"],boot["north"]-summary["north"])/21
        boot["centroid_displacement"]=radius
        spread.append(np.percentile(radius,95))
        for name,values in boot.items():
            lo,mid,hi=np.percentile(values,[2.5,50,97.5])
            reps.append(dict(key,trial=trial,unit=level,n=n,quantity=name,lo=lo,mid=mid,hi=hi))
            if name=="delta":
                lower.append(lo)
                upper.append(hi)
        for k,label in enumerate(labels):
            rows=r.iloc[index!=k]
            drops.append(dict(key,trial=trial,unit=level,dropped=label,remaining=len(rows),
                              delta=rows.delta.median(),center=rows.center.median()))
    tt=[row["delta"] for row in drops if row["unit"]!="sector"]
    summary.update(lo=min(lower),hi=max(upper),min_drop=min(tt),position_scatter=max(spread))
    checks=dict(coverage=coverage(t),amplitude_ratio=summary["ratio"]>3,
                signal=summary["snr"]>5,most=summary["above_two"]>=.75*len(t),
                omissions=all(d>0 for d in tt),pixel=summary["center"]>0,
                limits=summary["lo"]>0,position=summary["offset"]<.4,
                locations=summary["position_count"]>=.75*len(t))
    summary.update({"pass_"+k:v for k,v in checks.items()})
    summary["failures"]=" ".join(k for k,v in checks.items() if not v) or "none"
    summary["passes"]=all(checks.values())
    return summary,reps,drops


def compare(sectors):
    rules=[]
    draws=[]
    deletes=[]
    for name,z in sectors.groupby("ogle",sort=True):
        z=z.sort_values("sector").reset_index(drop=True)
        base=dict(ogle=name,role=z.role.iloc[0],paired=z.paired.iloc[0])
        choices={"all":z}
        if len(z)>4:
            idx=set(np.rint(np.linspace(0,len(z)-1,4)).astype(int))
            if z.iloc[sorted(idx)].detector.nunique()==1 and z.detector.nunique()>1:
                idx.remove(min(i for i in idx if i>0))
                idx.add(next(i for i in z.index if z.detector.iloc[i]!=z.detector.iloc[0]))
            choices["four"]=z.iloc[sorted(idx)]
        for tag,u in choices.items():
            t=u[u.usable].reset_index(drop=True)
            for trial in ["A","B"]:
                r,unc,drop=rule(dict(base,sample=tag,sectors=" ".join(u.sector.astype(str))),t,trial)
                rules.append(r)
                draws.extend(unc)
                deletes.extend(drop)
    return pd.DataFrame(rules),pd.DataFrame(draws),pd.DataFrame(deletes)


def controls(x):
    rows=[]
    for paired,g in x[x["sample"].eq("all")].groupby("paired"):
        real=g[g.trial.eq("A")]
        false=g[g.trial.eq("B")]
        assert len(real)==len(false)==10
        rows.append(dict(paired=paired,n=len(real),correct=real.passes.sum(),false_wins=false.passes.sum(),
                         passes=real.passes.sum()>=8 and not false.passes.any(),
                         radius95=np.percentile(real.offset,95)))
    return pd.DataFrame(rows)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("part",choices=["control","pilot","new"])
    part=p.parse_args().part
    t=read("sectors_"+part)
    summary,draws,loss=compare(t)
    if part=="control":
        c=controls(summary)
        print(c.to_string(index=False))
        save(c,"control_decision")
    else:
        c=read("control_decision")
        summary["radius_px"]=summary.position_scatter.clip(lower=max(.2,c.radius95.max()))
        summary["control_success"]=c.passes.all()
        summary["numerical_pass"]=summary.passes & summary.control_success
    save(summary,"rules_"+part)
    save(draws,"limits_"+part)
    save(loss,"deletions_"+part)
    cols=["ogle","sample","trial","amplitude","rival","lo","hi","snr","offset","passes","failures"]
    print(summary.loc[summary.trial.eq("A")|summary.passes|(part!="control"),cols].round(3).to_string(index=False))


if __name__=="__main__":
    main()
