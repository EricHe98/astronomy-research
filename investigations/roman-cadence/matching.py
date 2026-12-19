"""Measure losses to the first-position choice. Never replace an original gate."""
from scan import population,output
from align import SERIES,ARC
from windows import read,save,unit,pd,np


def eligible(table,visit):
    n,h=(400,16) if visit=="late" else (100,3)
    return table[(table.n>=n)&(table.hours>=h)&(table.comparisons>=20)
                 &np.isfinite(table.primary_score)&table.status.eq("fit")].copy()


def choose(group,controls,visit):
    """Rank by the original jointly fitted primary. Do not use the secondary score to select."""
    t=group[group.role.eq("target")].iloc[0]
    threshold=6 if visit=="late" else 4
    ref=t.flux0 if np.isfinite(t.flux0) else 18000.
    z=eligible(group,visit).sort_values(["primary_score","sep","row"],ascending=[False,True,True])
    pool=eligible(controls,visit)
    # Use the full comparable-cadence pool from the original scatter estimate.
    pool=pool[pool.n>=.8*t.window]
    out=dict(id=t.id,nominal=t.status,nominal_score=t.primary_score,nominal_n=t.n,
             nominal_cut=4*t.second_err,nominal_screen=t.screen,nominal_row=t.row,
             measured=len(z),controls=len(pool),controls_above=int(sum(pool.primary_score>=threshold)),
             controls_max=pool.primary_score.max(),clear=False)
    if z.empty:
        return dict(out,reason="no_score")
    a=z.iloc[0]
    rival=z.iloc[1].primary_score if len(z)>1 else np.nan
    reason=("weak" if a.primary_score<threshold else
            "competitor" if a.primary_score<2*rival else
            "no_control" if not len(pool) else
            "control" if a.primary_score<=out["controls_max"] else "clear")
    return dict(out,reason=reason,clear=reason=="clear",best_row=a.row,original=a.role=="target",
                ra=a.ra,dec=a.dec,sep=a.sep,n=a.n,primary=a.primary,score=a.primary_score,
                runner=rival,flux_ratio=a.flux0/ref,matched_flux=1/1.5<=a.flux0/ref<=1.5,
                second=a.second,cut=4*a.second_err,secondary_score=a.second_score,
                daily=a.max_daily,secondary_gate=a.screen)


def choices(visit,detectors):
    out=[]
    for sca in detectors:
        fits=pd.read_csv(output(visit,sca))
        controls=pd.read_csv(SERIES/f"{visit}-{sca}-controls.csv")
        for key,x in fits.groupby("id",sort=True):
            out.append(choose(x,controls[controls.id==key],visit))
    table=pd.DataFrame(out)
    assert table.id.is_unique
    return table.add_prefix(visit+"_").rename(columns={visit+"_id":"id"})


def audit(p,detectors):
    q=p[["id","kind","passes","early","late","early_det","late_det"]].copy()
    for visit in ["late","early"]:
        rows=choices(visit,detectors[visit])
        assert set(rows.id)==set(p.loc[p[visit+"_det"].isin(detectors[visit]),"id"])
        q=q.merge(rows,on="id",how="left",validate="one_to_one")
    q["comparison"]=np.select([q.late.eq(0),q.late_det.isin([2,5,6,11,16])],
                               ["short_only","development"],default="reserved_detectors")
    q["changed_detector"]=q.late.gt(0)&q.early.gt(0)&q.late_det.ne(q.early_det)
    a=unit(q.late_ra,q.late_dec)
    b=unit(q.early_ra,q.early_dec)
    q["offset"]=np.linalg.norm(a-b,axis=1)*ARC
    q["repeat"]=q.late_clear.eq(True)&q.early_clear.eq(True)&q.offset.le(.10)
    q["lost_long"]=q.late_original.eq(False)&q.late_clear.eq(True)
    q["lost_repeat"]=q.lost_long&q.repeat
    q["missing_or_weak"]=q.late_nominal_score.isna()|q.late_nominal_score.lt(4)
    q["matched_both"]=q.late_matched_flux.eq(True)&q.early_matched_flux.eq(True)
    q["both_dates"]=q.late.gt(0)&q.early.gt(0)
    q["within_original_radius"]=q.late_sep.le(.35)
    return q.sort_values("id")


def counts(q):
    total=[]
    for label,p in [("all",q),*q.groupby("comparison")]:
        for name,z in [("all",p),("both_dates",p[p.both_dates]),("different_detectors",p[p.changed_detector])]:
            total.append(dict(group=label,sample=name,n=len(z),long_position=z.late_clear.eq(True).sum(),
                two_positions=(z.late_clear.eq(True)&z.early_clear.eq(True)).sum(),repeat=z.repeat.sum(),
                changed_long=z.lost_long.sum(),changed_repeat=z.lost_repeat.sum(),
                changed_match_flux=(z.lost_repeat&z.matched_both).sum(),
                changed_outside=(z.lost_repeat&~z.within_original_radius).sum(),
                changed_missing_weak=(z.lost_repeat&z.missing_or_weak).sum(),
                changed_secondary=(z.lost_repeat&z.late_secondary_gate.eq(True)).sum()))
    return pd.DataFrame(total)


if __name__=="__main__":
    p=population()
    v=audit(p,{name:range(1,19) for name in ("early","late")})
    assert len(v)==v.id.nunique()==276
    h=counts(v)
    save(v,"positions")
    save(h,"position_counts")
    print(h.to_string(index=False))
    print(v[v.lost_repeat][["id","comparison","late_nominal","late_score","late_sep","early_score",
           "changed_detector","offset","matched_both","late_secondary_score"]].round(4).to_string(index=False))
