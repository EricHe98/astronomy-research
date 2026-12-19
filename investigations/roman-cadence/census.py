"""Denominators and thresholds, without promoting a positional failure or prior report."""
from windows import *
from images import LEAD,SECOND,THIRD,label_for


def location(visit,key,jump=False):
    tag=label_for(visit,key)+("_jump" if jump else "")
    pos=read("locations_"+tag)
    challenge=read("challenge_"+tag)
    assert len(pos)==4 and len(challenge)==2
    return "passed" if pos.screen.all() and challenge.passed.all() else "failed"


def ledger():
    t=read("targets")
    p=read("optical")
    old=read("previous_roman")
    other=read("other_roman")
    selected=old[old.by_name|old.within_half]
    q=t.merge(p[["id","freq","f0","passes","prior_multiple","status","score","recovered","inband"]]
        .add_prefix("I_").rename(columns={"I_id":"id"}),on="id",how="left",validate="one_to_one")
    q["interior"]=q.late+q.early>0
    q["previous_roman"]=q.id.isin(selected.id)
    q["previous_second"]=q.id.isin(selected[selected.previous_second].id)
    q["other_match"]=q.id.isin(other[other.within_half].id)
    q["long_single"]=(q.late==648)&(q.type=="singlemode")
    q["frozen"]=q.long_single&~q.I_prior_multiple.eq(True)
    q["unflagged"]=q.frozen&~q.previous_second
    q["fung_second"]=q.id.isin([THIRD,"OGLE-LMC-DSCT-08872"])
    q["no_prior"]=q.unflagged&~q.fung_second
    q["positive"]=(q.late==648)&q.type.eq("multimode")
    q["V_check"]=q.id.isin(read("visible").query("diagnostic").id)
    for visit in ["late","early"]:
        fits=read("stars_"+visit)
        keep=["id","n","status","choices","sep","hours","condition","point_error","scatter",
              "comparisons","primary","primary_score","second","second_err","second_score",
              "max_daily","screen"]
        f=fits[keep].add_prefix(visit+"_").rename(columns={visit+"_id":"id"})
        q=q.merge(f,on="id",how="left",validate="one_to_one")
    q["recorded_fit"]=q.late_status.eq("fit")
    q["coverage"]=(q.late_n>=400)&(q.late_hours>=16)
    q["primary_seen"]=q.late_primary_score>=4
    q["usable"]=q.recorded_fit&q.coverage&q.primary_seen&(q.late_comparisons>=20)
    q["cut_mmag"]=4000*q.late_second_err
    q["warning_match"]=(q.late_choices>1)|(q.late_sep>.25)
    q["warning_fit"]=(q.late_condition>30)|(q.late_scatter>3*q.late_point_error)
    q["I_and_late"]=q.I_passes.eq(True)&q.late_screen.eq(True)
    q["family_member"]=q.long_single&q.I_passes.eq(True)
    q["outcome"]=np.select(
        [~q.interior,q.late.eq(0),q.late_status.eq("no_clean_match"),q.I_status.eq("coverage"),
         ~q.recorded_fit,~q.coverage,~q.primary_seen,q.late_comparisons.lt(20),
         q.late_second_score.lt(4),q.late_max_daily.ge(1),
         q.positive,~q.I_passes.eq(True),q.previous_second|q.fung_second|q.I_prior_multiple.eq(True)],
        ["edge_or_outside","early_only","no_clean_match","no_ground_frequency","unreliable_fit",
         "short_window","primary_too_weak","few_comparisons","below_amplitude","daily_alternative",
         "positive_recovered","no_I_screen","previous_report"],default="review")
    for v,field in [("late","original_spatial"),("early","short_spatial")]:
        for jump in (False,True):
            results={k:location(v,k,jump) for k in (LEAD,SECOND,THIRD)}
            q[field+("_jump" if jump else "")]=q.id.map(results).fillna("untested")
    assert q.no_prior.sum()==160
    assert len(q)==283 and q.interior.sum()==276
    assert q.positive.sum()==6 and q.family_member.sum()==15
    assert [q[k].sum() for k in ["long_single","frozen","unflagged"]]==[195,189,161]
    assert q.loc[q.interior,"I_status"].notna().all()
    assert q.loc[q.late.gt(0),"late_status"].notna().all()
    assert q.loc[q.early.gt(0),"early_status"].notna().all()
    return q


def run():
    q=ledger()
    save(q,"ledger")
    rows=[]
    for name,sel in [("all",q.interior),("singles",q.interior&q.type.eq("singlemode")),
                     ("multiples",q.interior&q.type.eq("multimode")),("full_positive",q.positive),
                     ("full_single",q.long_single),("frozen",q.frozen),("no_earlier_flag",q.unflagged),
                     ("no_flag_including_Fung",q.no_prior),("Roman_m",q.long_single&q.previous_second),
                     ("forwarded",q.family_member)]:
        z=q[sel]
        r=z[z.usable]
        rows.append(dict(sample=name,n=len(z),long_any=(z.late>0).sum(),long_full=(z.late==648).sum(),
            coverage=z.coverage.sum(),I_screen=z.I_passes.eq(True).sum(),usable=len(r),
            nearby=z.warning_match.sum(),fit_warning=z.warning_fit.sum(),
            long_screen=z.late_screen.eq(True).sum(),both=z.I_and_late.sum(),
            cut16=r.cut_mmag.quantile(.16),median_cut=r.cut_mmag.median(),cut84=r.cut_mmag.quantile(.84),
            below_20=(r.cut_mmag<=20).sum(),below_30=(r.cut_mmag<=30).sum(),below_40=(r.cut_mmag<=40).sum()))
    h=pd.DataFrame(rows)
    save(h,"denominators")
    print(h.round(2).to_string(index=False))
    print(q[q.I_and_late|q.positive|q.late_screen.eq(True)][
        ["id","type","outcome","late_second","late_second_err","late_max_daily","late_screen"]].round(5).to_string(index=False))
    print(q[q.long_single].outcome.value_counts())


if __name__=="__main__":
    run()
