"""Describe the three DR4 outcomes on all identifiable stars and quantify selection effects.

The three-way rule was predefined. Cell-level checks, variants and bootstrap
bounds here are descriptive, added after examining the catalogue comparison.
"""
import numpy as np
import pandas as pd
from census import save
from epochs import read
from references import factor,NORMAL,BROAD


def cells(q,size=2,offset=0):
    r=np.floor((q.ra.to_numpy()+offset)/size).astype(int)
    d=np.floor((q.dec.to_numpy()+offset)/size).astype(int)
    return np.unique(np.stack((r,d),axis=1),axis=0,return_inverse=True)[1].ravel()


def bounds(q,values,n=5000,seed=601204):
    """Process each sky cell as a unit. Resample the occupied cells of the subset."""
    v=np.asarray(values,dtype=float)
    assert np.isfinite(v).all()
    result=[]
    for width,offset in [(2,0),(2,1),(4,0)]:
        ids=cells(q,width,offset)
        m=ids.max()+1
        sums=np.zeros((m,v.shape[1]+1))
        np.add.at(sums,ids,np.column_stack((np.ones(len(v)),v)))
        rng=np.random.default_rng(np.random.SeedSequence([seed,width,offset]))
        w=rng.multinomial(m,np.ones(m)/m,size=n)
        total=w@sums
        sample=total[:,1:]/total[:,0:1]
        rest=sums.sum(axis=0)-sums
        loo=rest[:,1:]/np.maximum(1,rest[:,0:1])
        for j in range(v.shape[1]):
            low,high=np.quantile(sample[:,j],[.025,.975])
            result.append(dict(index=j,width=width,offset=offset,cells=m,n=len(v),draws=n,
                               point=v[:,j].mean(),low=low,high=high,
                               drop_min=loo[:,j].min() if m>1 else np.nan,
                               drop_max=loo[:,j].max() if m>1 else np.nan))
    return result


def definitions(a):
    # All stable references are retained when sweeping comparison definitions.
    # The final two tests change only the trigger or only the external verdict.
    for name,ff,eps,gg,tol in [
        ("standard",NORMAL,.01,NORMAL,.01),("direct", (1.,),.01,(1.,),.01),
        ("wide",BROAD,.01,BROAD,.01),("tight",NORMAL,.001,NORMAL,.001),
        ("wide_reference",NORMAL,.01,BROAD,.01),("tight_trigger",NORMAL,.001,NORMAL,.01),
        ("direct_reference",NORMAL,.01,(1.,),.01)]:
        trigger=factor(a.p3,a.period4,ff,eps)
        yield name,np.select([trigger==0,np.isnan(trigger)],[0,1],2),gg,tol


def evaluation(a,tag,reference,stress=False):
    rows=[]
    limits=[]
    assert a[reference].gt(0).all()
    for test,tier,gg,tol in definitions(a):
        if test!="standard" and not stress:
            break
        b=a[["source_id","area","ra","dec","p3","period4","status","eligible","current","long"]].copy()
        b["tier"]=tier
        b["dispute"]=factor(b.p3,a[reference],gg,tol)==0
        b["match4"]=factor(b.period4,a[reference],gg,tol)>0
        b["direct4"]=factor(b.period4,a[reference],(1.,),tol)>0
        b["corrected"]=b.dispute&b.match4
        b["both_disputed"]=b.dispute&~b.match4&b.period4.notna()
        b["new_dispute"]=~b.dispute&~b.match4&b.period4.notna()
        for area,region in [("lmc",b[b.area=="lmc"]),("smc",b[b.area=="smc"]),("both",b)]:
            for group,part in region.groupby("tier"):
                key=dict(sample=tag,reference=reference,rule=test,area=area,tier=group)
                n=len(part)
                known=group!=1
                rows.append(dict(**key,parent=len(region),n=n,all_disputed=int(region.dispute.sum()),
                    disputed=part.dispute.sum(),old_compatible=(~part.dispute).sum(),
                    multiple_only=(part.match4&~part.direct4).sum() if known else np.nan,
                    new_compatible=part.match4.sum() if known else np.nan,
                    new_direct=part.direct4.sum() if known else np.nan,
                    corrected=part.corrected.sum() if known else np.nan,
                    both_disputed=part.both_disputed.sum() if known else np.nan,
                    new_dispute=part.new_dispute.sum() if known else np.nan,
                    no_link=part.status.ne("retrieve").sum(),eligible=part.eligible.sum(),
                    long_current=part.long.sum(),median_h=part.p3.median()*24,
                    median_reference_h=a.loc[part.index,reference].median()*24))
                if test=="standard" and tag in ("stable","all_pre_gaia","added_outside","all_old","all_current"):
                    cols=["dispute"]+(["match4","direct4","corrected"] if known else [])
                    for r in bounds(part,part[cols].to_numpy()):
                        limits.append(dict(**key,metric=cols[r.pop("index")],**r))
    return rows,limits


def main():
    a=read("verdicts").copy()
    e=a[a.eclipse]
    s=e[e.stable_ref]
    full=e[e.legacy]
    extra=e[~e.legacy]
    results=[]
    limits=[]
    for tag,q,k in [
        ("stable",s,"current"),("measurable",s[s.core],"current"),
        ("not_measurable",s[~s.core],"current"),("all_old",full,"period2016"),
        ("all_old_now",full,"current"),("all_pre_gaia",full[full.period_iii.notna()],"period_iii"),
        ("all_current",e,"current"),("new",extra,"current"),
        ("added_outside",extra[~extra.in_literature],"current"),
        ("added_linked",extra[extra.in_literature],"current"),
        ("revised",full[~full.stable_ref],"current"),
        ("small_motion",s[s["t-16_legacy"]],"current"),
        ("clean_image",s[s.ipd_frac_multi_peak.eq(0)&s.ruwe.lt(1.4)&s.sep.lt(.15)],"current"),
        ("no_alias",s[s.alias.eq("other")],"current")]:
        m,l=evaluation(q,tag,k,tag=="stable")
        results.extend(m)
        limits.extend(l)
    d=pd.DataFrame(results)
    assert (d.groupby(["sample","rule","area"]).n.sum()==d.groupby(["sample","rule","area"]).parent.first()).all()
    save(d,"catalogue_counts")
    save(pd.DataFrame(limits),"catalogue_errors")
    print(d[(d.area=="both")&(d.tier==0)&((d["sample"]=="stable")|(d.rule=="standard"))][
        ["sample","rule","n","disputed","new_compatible","corrected","both_disputed"]].to_string(index=False))

    # Inspect every changed clock that the current reference still accepts,
    # and every retained clock the current reference disputes, in all cohorts.
    q=e[(e.tier.eq(0)&e.factor_current.ne(0))|(e.tier.eq(2)&e.factor_current.eq(0))].copy()
    q["beat_per_day"]=2*(1/q.p3-1/q.current)
    q["sidereal_offset"]=q.beat_per_day.abs()-1.00273790935
    q["sidereal4"]=abs(2*(1/q.period4-1/q.current))-1.00273790935
    q["frequency_difference"]=q.frequency-q.frequency4
    q["sidereal_candidate"]=q.sidereal_offset.abs().lt(.0002)
    save(q[["area","source_id","dr4","ogle","ra","dec","legacy","stable_ref","core","tier","p3","p3_err",
            "period4","current","period2016","period_iii","factor_current","factor_newer","new_vs_current",
            "beat_per_day","sidereal_offset","sidereal4","frequency_difference","sidereal_candidate",
            "ratio","later","eligible","sep","ipd_frac_multi_peak","ruwe"]],"exceptions")


if __name__=="__main__":
    main()
