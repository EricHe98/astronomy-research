"""Equal-cost counts, every eligibility failure and conditional checks."""
import numpy as np
import pandas as pd
from epochs import read
from census import save
from policy import BUDGETS,METHODS,ordered,payout,keep_slots

PHASES=["minus2","minus1","plus1","plus2","quarter"]
MISSIONS=["rank","later","catalogue"]


def strategies(df,mode):
    assert mode in ("all","later","fallback")
    b=df.later.to_numpy()
    c=df.instability.to_numpy()
    orders=ordered(df,b,c)
    primary=df.eligible.to_numpy(bool)
    if mode=="later":
        assert np.isfinite(b).all()
        orders={k:v for k,v in orders.items() if k in MISSIONS}
    elif mode=="fallback":
        base=orders["rank"][0]
        for k in ["later","stability","combined"]:
            orders[k]=keep_slots(base,orders[k][0],primary)[None,:]
    else:
        assert np.isfinite(b).all() and np.isfinite(c).all()
    return orders


def comparison(df,name,wrong,mode="all",costs=(25,),track=False):
    assert df.source_id.is_monotonic_increasing
    bad=np.asarray(wrong)
    assert len(bad)==len(df) and np.isin(bad,[0,1]).all()
    bad=bad.astype(bool)
    o=strategies(df,mode)
    n=len(df)
    total=int(bad.sum())
    out=payout(o,np.ones(n,dtype=int),bad,costs)
    rows=[]
    ledger=[]
    for k,order in o.items():
        place=np.argsort(order[0])+1
        if track:
            ledger.append(pd.Series(place,index=df.source_id,name=k))
        for cost in costs:
            slots=int(out[f"slots_{cost}"][0])
            caught=int(out[f"{k}_{cost}"][0])
            assert int(bad[place<=slots].sum())==caught
            rows.append(dict(sample=name,mode=mode,method=k,cost=cost,n=n,disputes=total,checks=slots,
                             caught=caught,left=total-caught,other_checks=slots-caught,
                             precision=caught/slots if slots else np.nan,
                             recall=caught/total if total else np.nan,
                             expectation=slots*total/n,above_random=caught-slots*total/n,
                             boundary_id=df.source_id.iloc[order[0,slots-1]] if slots else ""))
    z=None
    if track:
        z=pd.concat(ledger,axis=1)
        z["sample"]=name
        z["area"]=df.area.iloc[0]
        z["checks"]=len(df)//4
        z["wrong"]=bad
        z=z.reset_index()
    return rows,z


def splits(x):
    return {
        "brightness":np.where(x.bright,"G<=19.5","fainter"),
        "old_rank":np.where(x.global_ranking.lt(.5),"below 0.5","0.5 or above"),
        "primary_width":np.select([x.derived_primary_ecl_duration.isna(),x.derived_primary_ecl_duration.lt(.2)],
                                  ["absent","narrow"],"wide"),
        "primary_depth":np.select([x.derived_primary_ecl_depth.isna(),x.derived_primary_ecl_depth.lt(.4)],
                                  ["absent","shallow"],"deep"),
        "colour":np.select([x.bp_rp.isna(),x.bp_rp.lt(.1)],["absent","blue"],"red"),
        "drift":np.select([x.drift.isna(),x.drift.lt(.05)],["absent","small"],"large"),
        "type":x.kind,"model":x.model_type,"alias":x.alias,
        "multiplicity":np.where(x.ipd_frac_multi_peak.gt(0),"multiple","single"),
        "astrometry":np.where(x.ruwe.ge(1.4),"high","low"),
        "offset":np.where(x.sep.ge(.15),"large","small"),
        "motion":np.where(x.pm.ge(5),"fast","slow"),
        "prior_ogle":np.where(x.prior_ogle,"linked","other"),
        "longer":np.where(x.long,"over two times","rest"),
        "mean_g":np.where(x.unreliable_g_photometry.eq(True),"warning","other"),
        "sky":(np.floor(x.ra/2).astype(int).astype(str)+"_"+np.floor(x.dec/2).astype(int).astype(str)),
    }


def subgroup(v,area):
    rows=[]
    a=v[v.stable_ref].copy()
    field=splits(a)
    for key,vals in field.items():
        for level,q in a.groupby(np.asarray(vals)):
            u=q[q.eligible]
            row=dict(area=area,field=key,group=level,all_n=len(q),all_wrong=int(q.wrong.sum()),
                     n=len(u),disagreements=int(u.wrong.sum()),slots=len(u)//4,
                     stable_wrong=int((u.stable&u.wrong.eq(1)).sum()),
                     median_later=u.later.median(),median_rank=u.global_ranking.median(),
                     median_ratio=u.ratio.median())
            if len(u):
                results,_=comparison(u,key,u.wrong)
                row.update({r["method"]:r["caught"] for r in results})
            rows.append(row)
    return rows


def coverage(x):
    rows=[]
    for area,q in x.groupby("area"):
        for sample,df in [("legacy",q[q.legacy]),("added",q[q.eclipse&~q.legacy]),("pulsator",q[q.pulsator]),
                          ("stable_reference",q[q.stable_ref]),("core",q[q.core])]:
            for k in ("paired_losses","later_losses"):
                for flag,count in df[k].str.get_dummies(sep="|").sum().items():
                    rows.append(dict(area=area,sample=sample,test=k,condition=flag,n=len(df),count=count))
    save(pd.DataFrame(rows),"eligibility")


def diagnostics(df,name):
    out=[]
    for status,q in df.groupby("factor_current"):
        out.append(dict(sample=name,factor=status,n=len(q),stable=q.stable.sum(),
                        within_20_percent=q.ratio.between(.8,1.2).sum(),
                        later_below_zero=q.later.lt(0).sum(),long=q.long.sum(),
                        **{f"{col}_{tag}":q[col].quantile(p) for col in [
                            "hours","current","later","ratio","global_ranking","drift","corrected_error",
                            "later_residual","phot_g_mean_mag","depth_i","derived_primary_ecl_duration"]
                           for tag,p in [("q25",.25),("median",.5),("q75",.75)]}))
    return out


def main():
    x=read("verdicts").sort_values("source_id").copy()
    v=read("variants")
    coverage(x)
    rows=[]
    ledger=[]
    by=[]
    summary=[]
    for area,a in x.groupby("area"):
        by.extend(subgroup(a,area))
        s=a[a.stable_ref]
        c=a[a.core]
        old=a[a.legacy&a.eligible]
        extra=a[a.eclipse&~a.legacy&a.eligible]
        third=old[old.period_iii.notna()]

        def run(df,name,column="factor_current",mode="all",budget=(25,),track=False):
            assert df[column].notna().all()
            results,places=comparison(df,name,df[column].eq(0),mode,budget,track)
            rows.extend(dict(area=area,verdict=column,**r) for r in results)
            if track:
                ledger.append(places)
            if name in ["core","fallback","later_only","new","outside_literature","early","weak"]:
                summary.extend(dict(area=area,**r) for r in diagnostics(df,name))

        run(c,"core",budget=BUDGETS,track=True)
        run(s,"fallback",mode="fallback",budget=BUDGETS,track=True)
        run(s[s.later_ok],"later_only",mode="later")
        run(s[np.isfinite(s.later)&np.isfinite(s.instability)],"weak")
        run(old,"2016","factor_old")
        run(old,"current")
        run(third,"early","factor_third",track=True)
        run(third[third.stable_ref&(third.factor_current.eq(0)==third.factor_third.eq(0))],
            "three_verdicts","factor_third")
        run(extra,"new",track=True)
        run(extra[~extra.in_literature],"outside_literature",track=True)
        run(extra[extra.in_literature],"in_literature")
        run(a[a.eclipse&a.eligible],"all_current")
        run(c[~c.unreliable_g_photometry.eq(True)],"no_warning")
        run(c[c["t-16_legacy"]],"motion16")
        run(c[c.refined_difference.abs().fillna(0).le(.001)],"depth_checked")
        run(c[c.alias=="other"],"no_6_12")
        run(c[c.tier.eq(1)],"missing_new_fit")
        for k in ("direct","broad","tight"):
            run(c,k,k)
        for k in PHASES:
            measured=np.isfinite(c[k])
            run(c[measured].assign(later=c.loc[measured,k]),k)
            if not measured.all():
                run(c[measured],k+"_common_nominal")
                run(c.assign(later=c[k],eligible=measured),k+"_fallback",mode="fallback")
        for rule in ("strict","numeric"):
            f=v.loc[v.rule==rule,["source_id","later","instability","eligible"]]
            d=s.drop(columns=["later","instability","eligible"]).merge(f,on="source_id",validate="one_to_one")
            run(d[d.eligible],rule)
            run(d,rule+"_fallback",mode="fallback")
            sub=c[c.source_id.isin(d.loc[d.eligible,"source_id"])]
            run(sub,rule+"_common_nominal")
            run(d[d.source_id.isin(sub.source_id)],rule+"_common_alternate")

    r=pd.DataFrame(rows)
    save(r,"comparison")
    save(pd.concat(ledger,ignore_index=True),"priority")
    save(pd.DataFrame(by),"subgroups")
    save(pd.DataFrame(summary),"distributions")
    p=x[x.pulsator].groupby(["area","kind","pulse_match"]).agg(
        n=("source_id","size"),paired_ok=("paired_ok","sum"),later_ok=("later_ok","sum"),
        eligible=("eligible","sum"),stable=("stable","sum"),median_later=("later","median"),
        median_ratio=("ratio","median"),median_rank=("global_ranking","median"))
    save(p.reset_index(),"pulsators")
    t=r[r["sample"].eq("core")]
    for area,d in t.groupby("area"):
        for k in METHODS:
            q=read("intervals")
            v=q[(q.area==area)&(q.metric=="yield_"+k)&(q.days==90)&(q["mode"]=="crossed")]
            np.testing.assert_allclose(v.sort_values("cost").point,d[d.method==k].sort_values("cost").precision)
    print(r[r.cost.eq(25)].pivot(index=["area","sample","checks"],columns="method",values="caught").to_string())


if __name__=="__main__":
    main()
