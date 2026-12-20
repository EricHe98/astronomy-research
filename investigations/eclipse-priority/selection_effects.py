"""Describe the ascertainment and physical scale behind the changed-period counts."""
import numpy as np
import pandas as pd
from census import save
from epochs import read
from clock_audit import bounds

LIMIT=17./24


def strata(e):
    """Do not infer physical Roche geometry or membership from a light-curve label."""
    paired=e[e.tier.ne(1)]
    for name,q,cols in [
        ("morphology",e,["kind"]),("reference_length",e,["kind","ground_short"]),
        ("new_length",paired,["kind","new_short"]),
        ("both_lengths",paired,["kind","ground_short","new_short"]),
        ("original_type",e[e.legacy],["old_kind","kind"]),
        ("pre_gaia_type",e[e.matched],["iii_type"]),
        ("brightness",e,["kind","bright"]),("motion",e,["kind","fast"]),
        ("old_rank",e,["kind","low_rank"]),("old_period",e,["kind","old_bin"]),
        ("candidate_quality",e,["kind","eligible"]),("contact_added",e,["kind","legacy"])]:
        for label,u in q.groupby(cols,observed=True):
            uc=u[u.tier.eq(0)]
            yield dict(split=name,variables=" ".join(cols),level=" ".join(map(str,label)),
                n=len(u),solutions=u.tier.ne(1).sum(),changed=len(uc),missing=u.tier.eq(1).sum(),
                retained=u.tier.eq(2).sum(),wrong=u.factor_current.eq(0).sum(),
                wrong_changed=uc.factor_current.eq(0).sum(),
                new_ok_changed=uc.new_vs_current.gt(0).sum(),
                wrong_retained=(u.tier.eq(2)&u.factor_current.eq(0)).sum(),
                wrong_missing=(u.tier.eq(1)&u.factor_current.eq(0)).sum(),
                median_pm=u.pm.median(),median_g=u.phot_g_mean_mag.median(),
                median_hours=u.hours.median(),median_ground_h=24*u.current.median())


def stats(e):
    for tag,a in [("stable",e[e.stable_ref]),("all",e),("added",e[e.eclipse&~e.legacy]),
                  ("outside",e[~e.legacy&~e.in_literature]),("early",e[e.matched&e.legacy])]:
        for tier,q in a.groupby("tier"):
            for col in ["hours","current_h","new_h","ratio","phot_g_mean_mag","max_i","depth_i","depth2_i",
                        "sep","pm","ratio_ground","bp_rp","old_deficit","i_deficit","drift",
                        "cycles_per_day","precision_minutes","uniform_rms","later_residual"]:
                z=q[col].dropna()
                if not len(z):
                    continue
                lo,q1,mid,q3,hi=z.quantile([.05,.25,.50,.75,.95])
                yield dict(sample=tag,tier=tier,quantity=col,total=len(q),n=len(z),
                           q05=lo,q25=q1,median=mid,q75=q3,q95=hi)


def matching(e):
    """Greedy matched comparison, no repeated controls. Distances use neither the release difference nor the ground period.

    Both a DR4 solution and comparable DR3 magnitude, period and sky direction
    are required. Matched counts are descriptive and conditional on availability.
    """
    pairs=[]
    measures=[]
    for area,x in e[e.tier.ne(1)].groupby("area"):
        c=x[x.kind.eq("C")].sort_values("source_id")
        n=x[x.kind.eq("NC")].sort_values("source_id")
        # Criteria fixed after seeing the type split. Include a tighter match on rank.
        for rule in ("period_light","also_rank"):
            candidates=[]
            for r in c.itertuples():
                logp=np.log(n.p3.to_numpy()/r.p3)/np.log(1.1)
                dg=(n.phot_g_mean_mag.to_numpy()-r.phot_g_mean_mag)/.5
                dr=(n.global_ranking.to_numpy()-r.global_ranking)/.05
                d2=dg*dg+logp*logp
                keep=(abs(dg)<=1)&(abs(logp)<=1)
                if rule=="also_rank":
                    keep&=abs(dr)<=1
                    d2+=dr*dr
                for j in np.flatnonzero(keep):
                    candidates.append((d2[j],r.source_id,n.source_id.iloc[j]))
            used=set()
            q=x.set_index("source_id")
            here=[]
            for cost,left,right in sorted(candidates):
                if left in used or right in used:
                    continue
                used.update([left,right])
                u,w=q.loc[left],q.loc[right]
                here.append(dict(area=area,match=rule,contact=left,other=right,cost=cost,
                                 dG=w.phot_g_mean_mag-u.phot_g_mean_mag,ratio=w.p3/u.p3,
                                 rank_difference=w.global_ranking-u.global_ranking,
                                 changed_c=u.tier==0,changed_nc=w.tier==0,
                                 short_c=u.ground_short,short_nc=w.ground_short))
            p=pd.DataFrame(here)
            measures.append(dict(area=area,match=rule,contact=len(c),other=len(n),pairs=len(p),
                                 changed_c=p.changed_c.sum(),changed_nc=p.changed_nc.sum(),
                                 both_short=(p.short_c&p.short_nc).sum(),
                                 changed_nc_both_short=(p.short_c&p.short_nc&p.changed_nc).sum(),
                                 median_abs_dG=p.dG.abs().median(),median_abs_logp=np.abs(np.log(p.ratio)).median(),
                                 median_abs_rank=p.rank_difference.abs().median()))
            pairs.extend(here)
    save(pd.DataFrame(pairs),"type_pairs")
    save(pd.DataFrame(measures),"type_sensitivity")


def main():
    a=read("verdicts")
    e=a[a.eclipse].merge(read("precursor")[["source_id","iii_type","matched"]],on="source_id",validate="one_to_one")
    e=e.copy().assign(ground_short=e.current.lt(LIMIT),new_short=e.period4.lt(LIMIT),fast=e.pm.ge(5),
               old_bin=pd.cut(e.hours,[0,6,9,12,15,17],right=False),
               current_h=24*e.current,new_h=24*e.period4,ratio_ground=e.current/e.p3,
               old_deficit=1.-10.**(-.4*e.derived_primary_ecl_depth),i_deficit=1.-10.**(-.4*e.depth_i),
               cycles_per_day=1/e.current,precision_minutes=1440*e.p3_err)
    out=[]
    limits=[]
    for area,q in [("lmc",e[e.area=="lmc"]),("smc",e[e.area=="smc"]),("both",e)]:
        for tag,t in [("all",q),("stable",q[q.stable_ref])]:
            out.extend(dict(area=area,sample=tag,**r) for r in strata(t))
            changed=t[t.tier.eq(0)]
            vals=np.column_stack([changed.current.gt(LIMIT),changed.period4.gt(LIMIT),
                                  changed.current.gt(2.02*changed.p3),changed.new_vs_current.eq(0)])
            for r in bounds(changed,vals):
                metric=["ground_over_17","new_over_17","ground_over_twice","new_disputed"][r.pop("index")]
                limits.append(dict(area=area,sample=tag,metric=metric,**r))
    save(pd.DataFrame(out),"selection_effects")
    save(pd.DataFrame(limits),"selection_limits")
    save(pd.DataFrame(stats(e)),"physical")
    matching(e)
    print(read("type_sensitivity").round(4).to_string(index=False))


if __name__=="__main__":
    main()
