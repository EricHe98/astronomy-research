"""Fast offline consistency checks for the evidence package. No archive or cache access."""
import argparse
import json
from pathlib import Path
import re
import numpy as np
import pandas as pd

D=Path(__file__).resolve().parent
LEAD="OGLE-LMC-DSCT-08375"
DATES={"late":648,"early":216}


def read(stem):
    return pd.read_csv(D/(stem+".csv"))


def ids(frame,expected):
    assert frame.id.is_unique and set(frame.id)==set(expected)


def hashes(column):
    assert column.str.fullmatch("[a-f0-9]{64}").all()


def check_ground():
    t=read("targets")
    assert t.id.nunique()==len(t)==283
    p=t[t.late+t.early>0]
    assert len(p)==276 and (p.type=="singlemode").sum()==266
    assert ((p.late==648)&(p.early==216)).sum()==155
    assert ((p.late==648)&(p.early==216)&(p.early_det!=p.late_det)).sum()==51
    for key in ["optical","visible","season_confirmation"]:
        ids(read(key),p.id)
    opt=read("optical")
    m=opt[opt.kind=="multimode"]
    assert len(m)==10 and m.inband.sum()==9 and m[m.inband].recovered.sum()==7
    singles=opt[opt.kind=="singlemode"]
    assert singles.passes.sum()==22 and singles.status.eq("coverage").sum()==2
    assert singles.loc[singles.score.idxmax(),"id"]==LEAD
    assert len(singles[singles.passes&singles.late.eq(648)])==15
    tri=read("trials")
    assert not tri.duplicated(["id","band"]).any()
    assert set(tri.loc[tri.band=="target","id"])==set(opt.loc[opt.status!="coverage","id"])
    assert read("third_phase").groupby("id").size().value_counts().to_dict()=={2:58}
    assert read("visible").query("id==@LEAD").status.item()=="no_V"
    assert read("previous_roman").query("id==@LEAD").previous_second.item()
    return p


def check_case():
    a=read("optical").query("id==@LEAD").iloc[0]
    assert a.used==a.records==826 and a.seasons==11
    old=read("historical").query("star==565584 and method=='dia2'").iloc[0]
    assert old.n==459 and old.second_worst_alias<1 and old.primary_worst_alias<1
    v=read("visits")
    assert v.start.nunique()==v.header.nunique()==v.name.nunique()==len(v)==864
    assert v.groupby("date").listed.sum().to_dict()=={"early":216,"late":579}
    for visit,n in DATES.items():
        im=read("images_"+visit)
        assert len(im)==n and im.hjd.is_monotonic_increasing
        hashes(im.sha256)
        hashes(im.header)
        assert im.name.tolist()==v.loc[v.date==visit,"name"].tolist()
        assert im.header.tolist()==v.loc[v.date==visit,"header"].tolist()
        assert set(im.step)==set(range(n))
        assert not read("challenge_"+visit).passed.any()
        assert read("challenge_"+visit+"_jump").passed.all()
        assert not read("locations_"+visit).screen.all()
    x=read("locations_early_jump")
    assert not x.screen.any() and x.separation.between(.77,.79).all()
    assert read("locations_late_jump").screen.all()
    assert (read("bright_core_late").dq==4).sum()==525
    assert read("mask_audit_late").query("allow_jump==False").displaced.sum()==1
    cores=read("target_core")
    assert len(cores)==864 and not cores.duplicated(["visit","step"]).any()
    assert cores.loc[cores.low_qe,["visit","step","dq"]].values.tolist()==[["early",7,8196]]
    st=read("stability_late")
    assert st.second.between(.031,.032).all()
    assert st.loc[st.model=="listed","n"].item()==579
    f=read("folds")
    assert f.groupby("data").n.sum().to_dict()=={"OGLE-II":459,"OGLE-IV":826,"late":648}
    assert len(f)==36 and (f.error>0).all()
    c=json.loads((D/"context.json").read_text())
    np.testing.assert_allclose([a.f0/a.freq,24/(a.freq-a.f0),1/a.f0*24,1/a.freq*24],
        [c["ratio"],c["beat_h"],c["longer_h"],c["shorter_h"]])
    np.testing.assert_allclose(10**(-c["mag_offset"]/5),.8475,atol=.0001)
    assert c["n_band"]==len(read("peers"))==470
    assert c["n_close"]==read("peers").close.sum()==54
    for name in ["two-clocks","neighbour","short-visit"]:
        assert (D/(name+".png")).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def check_field(p):
    for stem in ["positions","transfers"]:
        ids(read(stem),p.id)
    led=read("ledger")
    ids(led,read("targets").id)
    assert [int(led[k].sum()) for k in ["long_single","frozen","unflagged","positive"]]==[195,189,161,6]
    for visit,n in DATES.items():
        files=read("catalogues_"+visit)
        names=read("visits").query("date==@visit").name
        want={a.replace("_wfi11_",f"_wfi{i:02}_") for a in names for i in range(1,19)}
        assert len(files)==n*18 and set(files.name)==want
        hashes(files.sha256)
        assert files.retained.between(1,files.n).all()
        fit=read("stars_"+visit)
        ids(fit,p.loc[p[visit]>0,"id"])
        assert fit.set_index("id").window.eq(p.set_index("id").loc[fit.id,visit]).all()
        q=pd.concat([fit,read("neighbours_"+visit)],ignore_index=True)
        missing=q.status.eq("no_clean_match")
        assert q.loc[missing,"n"].eq(0).all()
        used=q[~missing]
        reasons=["used","outside","unmatched","duplicate","flag","photometry","zero_point"]
        assert used[reasons].sum(axis=1).eq(n).all() and used.used.eq(used.n).all()
        assert used.outside.add(used.window).eq(n).all()
        keep=used[used.second_err.notna()]
        se=keep[["second_half","second_two","second_reg","second_noise"]].max(axis=1).clip(lower=.004)
        np.testing.assert_allclose(keep.second_err,se)
        passed=(keep.n>=400)&(keep.hours>=16)&(keep.second_score>=4)&(keep.max_daily<1)
        assert (passed==keep.screen).all()
        a=fit.query("id==@LEAD").iloc[0]
        assert a.n==n and bool(a.screen)==(visit=="late")
        if visit=="late":
            assert a.comparisons==228 and a.controls_stronger==0 and 5.04<a.second_score<5.06
    fam=read("family")
    ids(fam,led.loc[led.family_member,"id"])
    assert len(fam)==15
    ctrl=read("family_controls")
    assert not ctrl.duplicated(["sca","row"]).any()
    assert set(ctrl.id).issubset(fam.id)
    assert fam.controls.sum()==len(ctrl)
    if "sets" in fam:
        peaks=read("family_maxima").maximum
        assert len(peaks)==fam.controls.min() and fam.sets.eq(len(peaks)).all()
        for a in fam.dropna(subset=["score"]).itertuples():
            assert a.sets_above==(peaks>=a.score).sum()
    assert led.loc[led.id==LEAD,"original_spatial"].item()=="failed"
    x=read("transfers").query("id==@LEAD").iloc[0]
    for k in ["rms_primary","rms_screen","rms_coupled","screen_err","coupled_err"]:
        np.testing.assert_allclose(x[k],read("prediction_summary")[k].item())
    y=read("positions")
    assert y.loc[y.repeat,"offset"].le(.10).all()
    assert (y.lost_repeat==(y.lost_long&y.repeat)).all()
    assert not y.loc[y.lost_repeat,"late_original"].eq(True).any()
    assert not y.loc[y.repeat,"early_clear"].eq(False).any()
    params=read("parameters")
    ids(params,p.id)
    z=params[params.adjusted_mmag.notna()]
    assert z.usable.all() and z.status.eq("fit").all()
    assert (z.adjusted_mmag>=z.cut_mmag-1.e-7).all()
    np.testing.assert_allclose(z.adjusted_mmag,4000*z.conservative)
    assert (z.retained>0).all() and z.retained.max()<=1.0000001
    assert not z[z.survives.eq(True)].late_screen.eq(False).any()
    for a in read("sensitivity").itertuples():
        h=params[params[a.sample]]
        assert len(h)==a.parent
        h=h[h.adjusted_mmag.notna()]
        if a.clear_required:
            h=h[h.clear_original]
        assert len(h)==a.sensitive
        if len(h):
            np.testing.assert_allclose(h.adjusted_mmag.median(),a.median)
    assert read("position_counts").query("group=='all' and sample=='all'").changed_repeat.item()==y.lost_repeat.sum()


def check_assignments():
    q=read("positions")
    v=read("reference_stars")
    ids(v,q.loc[q.late==648,"id"])
    assert len(v)==201
    assert v.trace.str.fullmatch("[UMARFCS]{648}").all()
    assert (v["first"]==v.trace.str[0]).all()
    for k,label in zip("UMARFCS",["no_landmark","missing","ambiguous","radius","quality","closer","selected"]):
        assert (v.trace.str.count(k)==v[label]).all()
    assert (v[["empty","one","multiple"]].sum(axis=1)==648).all()
    h=read("reference_frames")
    assert h.groupby("sample").size().eq(648).all()
    assert h[h["sample"]=="full"].n.eq(201).all()
    for key,idx in [("distinct",v.late_clear),("repeat",v.repeat),
                    ("reserved",v.repeat&v.comparison.eq("reserved_detectors")),
                    ("changed",v.repeat&v.changed_detector)]:
        got=h[h["sample"]==key].sort_values("step")
        assert got.n.eq(idx.sum()).all()
        signals=np.array([list(t) for t in v.loc[idx,"trace"]])=="S"
        np.testing.assert_array_equal(signals.sum(axis=0),got.picked)
    row=v[v.id.str.endswith("08156")].iloc[0]
    assert row["first"]=="F" and row.lost_repeat
    m=read("mispaired")
    assert len(m)==310 and (m.id!=m.donor).all() and m.groupby("id").size().eq(2).all()
    assert (m.repeat==(m.late_clear&m.early_clear&m.offset.le(.10))).all()
    assert (m.resolved==(m.late_nearest>1)).all()
    for shift,x in m.groupby("shift"):
        assert shift in (51,103)
        np.testing.assert_array_equal(np.roll(x.id,-shift),x.donor)
    for date in DATES:
        hashes(m[date+"_sha256"])
    a=read("position_prior")
    b=read("position_credit")
    ids(b,q.id)
    assert (a.consistent==(a.repeat&a.late.le(.10)&a.early.le(.10)&a.period_difference.le(.01))).all()
    assert set(b.loc[b.any_consistent,"id"])==set(a.loc[a.consistent,"id"])
    gaia=read("gaia_eligibility")
    assert gaia.id.nunique()==6 and not gaia[gaia.id.str.endswith("08358")].found.any()


def check_supplements():
    p=read("ledger")
    assert p.no_prior.sum()==160 and p.fung_second.sum()==2
    assert p.loc[p.positive,"late_screen"].eq(True).sum()==3
    assert set(p.loc[p.positive&p.late_screen.eq(True),"id"].str[-5:])=={"01372","01403","08830"}
    side=read("sidebands")
    assert len(side)==390 and side.groupby("id").size().eq(2).all()
    assert set(side.id)==set(p.loc[p.long_single,"id"])
    wide=read("wide_family")
    ids(wide,p.loc[p.long_single&p.late_second_score.notna(),"id"])
    assert wide.controls.sum()==read("wide_control_hashes").n.sum()
    assert len(read("supermacho_ground"))==12
    selected=p.positive|(p.long_single&p.late_screen.eq(True))
    hits=read("older_coverage")
    assert set(hits.id)==set(p.loc[selected,"id"])
    assert hits.groupby("id").size().eq(2).all()
    for suffix in ("08358","08808"):
        row=p[p.id.str.endswith(suffix)].iloc[0]
        assert row.late_screen and not row.family_member
        for visit,n in DATES.items():
            tag=suffix+"_"+visit
            im=read("images_"+tag)
            assert im.name.nunique()==len(im)==n and im.hjd.is_monotonic_increasing
            hashes(im.sha256)
            hashes(im.header)
            assert im.step.to_list()==list(range(n))
            for mask in ("","_jump"):
                loc=read("locations_"+tag+mask)
                test=read("challenge_"+tag+mask)
                field=("original" if visit=="late" else "short")+"_spatial"+mask
                assert (row[field]=="passed")==bool(loc.screen.all() and test.passed.all())
                for label in (["","ratio_","inverse_"] if suffix=="08808" else [""]):
                    z=read("locations_"+label+tag+mask)
                    assert len(z)==4 and z.n.eq(n).all()
                    gates=(z.to_anchor<.10)&(z.separation+2*z.error<.15)&(z.rival_ratio<.75)
                    assert (gates==z.screen).all()
    perf=read("other_performance").set_index("model")
    assert perf.n.eq(167).all() and perf.loc["screen","rms"]<perf.loc["primary","rms"]
    assert len(read("other_predictions"))==167
    fixed=read("fung_fixed")
    assert fixed.id.nunique()==2
    assert fixed.query("role=='target'").groupby(["id","visit"]).proposal.nunique().eq(3).all()
    pri=read("fung_comparisons")
    z=pri[pri.id.str.endswith("08847")&pri.visit.eq("late")&pri.alias.eq(0)&pri["style"].eq("ordinary")]
    u=z[z.cao.eq(True)&z.model.eq("reported")].iloc[0]
    assert not u.nominal and u.amplitude>.04 and u.improvement>0
    assert len(read("fung_terms")) and len(read("fung_predictions"))
    for fig in ["field-screen","other-detector","period-alternatives","reference"]:
        assert (D/(fig+".png")).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def check_missed():
    names={"OGLE-LMC-DSCT-08156","OGLE-LMC-DSCT-08740"}
    p=read("positions")
    assert set(p.loc[p.lost_repeat&p.late_secondary_gate.eq(True),"id"])==names
    assert set(read("neighbours_late").query("screen").id)==names
    ids(read("missed_errors"),names)
    details=read("missed_locations")
    assert len(details)==16 and not details.duplicated(["id","visit","jump","model"]).any()
    for key in names:
        a=p[p.id==key].iloc[0]
        assert a.late_nominal=="no_clean_match"
        for date,n in DATES.items():
            tag=key[-5:]+"_"+date
            im=read("images_"+tag)
            assert len(im)==n and im.name.is_unique and im.hjd.is_monotonic_increasing
            assert im.step.tolist()==list(range(n))
            hashes(im.header)
            hashes(im.sha256)
            target=read("neighbours_"+date)
            match=target[target.id.eq(key)&target.row.eq(a[date+"_best_row"])]
            assert len(match)==1
            np.testing.assert_allclose(match.primary_score.item(),a[date+"_score"])
            for mask in ("","_jump"):
                z=read("locations_"+tag+mask)
                assert len(z)==4 and z.n.eq(n).all()
                d=details[details.id.eq(key)&details.visit.eq(date)&details.jump.eq(bool(mask))]
                assert len(d)==2 and d.both.all()==z.screen.all()
                assert d.control.all()==read("challenge_"+tag+mask).passed.all()
    old=read("missed_older_stars")
    good=old[old.matched&old.method.eq("dia2")].iloc[0]
    assert good.n==452 and good.primary_clear and not good.second_clear
    assert (D/"missed.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def check_primary():
    p=read("positions")
    g=read("guide")
    ids(g,p.loc[p.repeat,"id"])
    assert p.both_dates.sum()==157 and len(g)==117 and g.lost_repeat.sum()==23
    assert g.loc[g.lost_repeat,"any_consistent"].sum()==22
    assert g.changed_detector.sum()==38 and (g.lost_repeat&g.changed_detector).sum()==6
    assert (g.both&g.lost_repeat).sum()==21 and g.both.sum()==109
    assert set(g.loc[g.lost_repeat&~g.both,"id"].str[-5:])=={"08162","08776"}
    x=read("primary_checks")
    f=x[x.role.eq("optical")]
    ids(f,g.id)
    assert (f.retained>0).all() and f.retained.max()<=1.000001
    z=x[x.role.ne("initial")]
    assert (z.both==((z.weak_score>=6)&(z.scale<.05)&(z.max_drift<.10))).all()
    np.testing.assert_allclose(z.weak_score,z.weakest/z.error)
    np.testing.assert_allclose(z.retained,z.cycle_leverage/z.all_leverage)
    np.testing.assert_allclose(z.max_drift,np.maximum(abs(z.all_change),abs(z.cycle_change)))
    np.testing.assert_allclose(z.scale,np.sqrt(z.early_scale**2+z.period_scale**2+
                               (z.error/(2*np.pi*z.weakest))**2+1.e-6))
    for tag in ("cycle","all"):
        np.testing.assert_allclose(z[tag+"_change"],(z[tag+"_phase"]+z.gap*z.f-z.early_phase+.5)%1-.5,atol=1.e-7)
    t=read("primary_totals")
    h=z.merge(g[["id","lost_repeat","changed_detector","comparison"]],on="id",validate="many_to_one")
    for a in t.itertuples():
        q=h[h.role.eq(a.clock)]
        if a.sample=="lost":
            q=q[q.lost_repeat]
        elif a.sample=="new_chip":
            q=q[q.changed_detector]
        elif a.sample=="reserved_lost":
            q=q[q.lost_repeat&q.comparison.eq("reserved_detectors")]
        assert (len(q),q.id.nunique())==(a.n,a.stars)
        assert [int(q[k].eq(True).sum()) for k in ("amplitude_pass","phase_pass","both")]==[a.amplitude,a.phase,a.both]
    m=read("mispaired")
    assert m.repeat.sum()==18 and m.resolved.sum()==181 and not (m.repeat&m.resolved).any()
    assert z[z.role.eq("other")].both.eq(True).sum()==1
    ast=read("astrometry")
    ids(ast,p.loc[p.late.eq(648),"id"])
    assert ast.repeat.sum()==117
    for a in read("astrometry_counts").fillna({"omit":""}).itertuples():
        q=ast[ast.repeat]
        if a.sample.startswith("stress"):
            q=q[q.both.eq(True)]
        if a.sample.endswith("_reserved"):
            q=q[q.comparison.eq("reserved_detectors")]
        if a.sample.endswith("_changed"):
            q=q[q.changed_detector]
        if a.omit:
            q=q[q[a.omit+"_det"]!=a.detector]
        same=q[a.rule].eq(q.late_best_row)
        base=q["first"].eq(q.late_best_row)
        assert len(q)==a.n and a.agree==same.sum() and a.empty==q[a.rule].isna().sum()
        assert a.recovered==(same&~base).sum() and a.lost==(base&~same).sum()
        assert a.agree+a.other+a.empty==a.n
    b=read("brightness")
    ids(b,g.id)
    d=b[b.status!="same"]
    assert len(d)==12 and d.both.sum()==10 and (d.measurable&d.both).sum()==8
    for v in DATES:
        a=d.dropna(subset=[v+"_delta"])
        np.testing.assert_allclose(a[v+"_delta"],a[v+"_near_AB"]-a[v+"_pulse_AB"],atol=1.e-9)
        np.testing.assert_allclose(a[v+"_factor"],10**(a[v+"_delta"]/5))
        assert (a[v+"_scale"]>=a.floor-1.e-8).all()
    hits=d[d.both&d.late_delta.abs().gt(.34)]
    assert set(hits.id.str[-5:])=={"08383","08670","08888"} and hits.measurable.all()
    assert (hits.early_delta<-.9).all() and (hits.late_delta<-.9).all()
    for name in ["catalogue-clocks","primary-positions","brightness"]:
        assert (D/(name+".png")).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def check_controls():
    q=read("flux_controls")
    assert len(q)==234 and not q.duplicated(["id","visit"]).any()
    hashes(q.sha256)
    assert (q.overlap<=q.total).all() and (q.eligible<=q.comparisons).all()
    np.testing.assert_allclose(q.revised,q.amplitude/q.error)
    threshold=np.where(q.visit.eq("late"),6,4)
    gate=(q.revised>=threshold)&(q.revised>q.maximum)&(q.revised>q.old_max)&(q.eligible>0)
    gate&=q.runner.isna()|(q.revised>=2*q.runner)
    assert (gate==q.passes).all()
    x=read("reviewed_positions")
    ids(x,read("guide").id)
    assert (x.robust==(x.both&x.late_passes&x.early_passes&(x.updated_scale<.05))).all()
    for v in DATES:
        rows=q[q.visit==v].set_index("id").loc[x.id]
        np.testing.assert_allclose(rows.revised,x[v+"_revised"])
        np.testing.assert_array_equal(rows.passes,x[v+"_passes"])


def check_names():
    four={"08525","08589","08670","08888"}
    a=read("counterpart_pairs")
    assert len(a)==206 and a.blank.sum()==20 and a.named.sum()==186
    assert (a.known.isna()==a.blank).all()
    np.testing.assert_allclose(a.frac,abs(a.roman_h/a.ogle_h-1),atol=1.e-8)
    u=a[a.blank&a.frac.le(.01)]
    assert len(u)==4 and set(u.id.str[-5:])==four and u.frac.max()<.00065
    assert u.sep.between(.5,.8).all() and u.source.is_unique
    ids(read("counterpart_neighbours"),u.id)
    z=read("counterpart_trials")
    assert len(z)==532
    for kind,n,maximum,events in [("original",1,4,4),("displaced",256,2,44),("rotated",275,3,115)]:
        r=z[z.trial.eq(kind)]
        assert len(r)==n and r.blank_two_1pct.max()==maximum and r.blank_two_1pct.sum()==events
        assert (r.blank_two_tight<=r.blank_two_1pct).all()
        assert (r.blank_one_1pct<=r.blank_two_1pct).all()
    dis=read("counterpart_displaced")
    rot=read("counterpart_rotations")
    assert (dis.blank&dis.frac.le(.01)).sum()==44 and rot.blank.sum()==115
    assert (rot.id!=rot.donor).all() and rot.frac.max()<=.01
    x=read("counterpart_phases")
    ids(x,read("guide").id)
    assert x.named.sum()==105 and x.proposal.sum()==4 and not (x.proposal&x.named).any()
    assert (x.named&x.within).sum()==92 and x[x.proposal].within.all()
    np.testing.assert_allclose(x.adopted,np.maximum(x.empirical,x.scale))
    np.testing.assert_allclose(x.residual,(x.observed-x.predicted-x.centre+.5)%1-.5,atol=1.e-8)
    assert np.isclose(x.empirical.iloc[0],.110,atol=.001)


def check_maps():
    h=read("cross_identifications")
    ids(h,read("counterpart_neighbours").id)
    masks=[]
    for v,n in DATES.items():
        t=read("counterpart_maps_"+v)
        r=read("counterpart_displaced_"+v)
        omissions=read("counterpart_omissions_"+v)
        keys=["id","model","jump"]
        assert len(t)==len(r)==16 and not t.duplicated(keys).any()
        np.testing.assert_array_equal(t.sort_values(keys).control,r.sort_values(keys).passed)
        assert (t.passed==(t.control&t.location)).all()
        assert (t.location==((t.to_anchor<.10)&(t.to_anchor+2*t.error<.15)&(t.rival_ratio<.75))).all()
        assert t.n.eq(n).all() and t.error.min()>=.02
        for name in h.id:
            im=read("images_"+name[-5:]+"_"+v)
            assert im.name.nunique()==len(im)==n and im.hjd.is_monotonic_increasing
            assert im.step.tolist()==list(range(n))
            hashes(im.sha256)
            hashes(im.header)
        for suffix,jump in [("strict",False),("jump",True)]:
            assert len(omissions[omissions.jump.eq(jump)])>0
            m=v+"_"+suffix+"_passed"
            np.testing.assert_array_equal(t[t.jump.eq(jump)].groupby("id").passed.all().loc[h.id],h[m])
            masks.append(m)
    assert (h.images==h[masks].all(axis=1)).all()
    other=read("additional_results").set_index("id").loc[h.id]
    np.testing.assert_array_equal(h.other_contradiction,other.contradiction)
    np.testing.assert_array_equal(h.other_passed,other.passed)
    assert (h.complete==(h.images&h.robust&h.astrometric_match&~h.either_contradiction&~h.other_contradiction)).all()
    assert (h.complete==h.assessment.eq("probable")).all()
    coverage=read("counterpart_coverage")
    assert len(coverage)==32 and not coverage.duplicated(["id","role","visit","jump"]).any()
    assert (coverage.zero+coverage.jump_only+coverage.other==coverage.n).all()
    assert (coverage.sufficient<=coverage.cells).all()
    assert ((coverage.sufficient>0)==(coverage.maximum>=.6*coverage.n)).all()
    assert h.loc[~h.stable_location,"assessment"].eq("inconclusive").all()
    for _,row in coverage.groupby(["id","visit","role"]):
        r=row.sort_values("jump")
        assert r.jump_only.nunique()==1 and r.maximum.is_monotonic_increasing
    for name in ["counterpart-maps","counterpart-jump","which-star"]:
        assert (D/(name+".png")).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def check_forecast():
    frames=read("additional_frames")
    assert len(frames)==341 and frames.eligible.sum()==328 and frames.fileSetName.is_unique
    assert (frames.eligible==(frames.edge>5)).all()
    times=read("additional_times")
    names=set(frames.loc[frames.eligible,"fileSetName"])
    assert set(times.name)==names and len(times)==328
    assert (times.clock.eq("Earth")==times.program.eq(1008)).all() and times.trial_s.abs().max()<1
    hashes(times.header)
    files=read("additional_catalogues")
    assert set(files.name)==names and len(files)==328
    hashes(files.sha256)
    scores=read("additional_scores")
    assert not scores.duplicated(["id","row"]).any()
    z=scores[["used","outside","unmatched","duplicate","flag","photometry","zero_point"]].sum(axis=1)
    np.testing.assert_array_equal(z,scores.id.map(times.groupby("id").size()))
    assert (scores.n==scores.used).all()
    fits=read("additional_results")
    series=read("additional_series")
    programmes=read("additional_programmes")
    assert len(programmes)==20 and not programmes.duplicated(["id","program"]).any()
    field=read("additional_field_scatter")
    assert (field.dof>=0).all() and (field.dof.gt(0)==field.rms.notna()).all()
    assert not field.duplicated(["id","program","row"]).any()
    for x in programmes.itertuples():
        past=field[field.id.eq(x.id)&field.program.eq(x.program)].rms.dropna()
        assert x.controls==len(past)
        if len(past):
            np.testing.assert_allclose(x.control_median,past.median())
    for a in fits.itertuples():
        p=programmes[programmes.id==a.id]
        assert p.used.sum()==a.n and p.available.sum()==times.id.eq(a.id).sum()
        np.testing.assert_allclose([p["dot"].sum()/p.leverage.sum(),p.prediction.sum()/a.n,
                                    p.null.sum()/a.n],[a.slope,a.forecast,a.null])
    ids(fits,times.id.unique())
    hashes(fits.codes_sha256)
    assert set(series.name).issubset(names)
    for a in fits.itertuples():
        u=series[(series.id==a.id)&(series.role=="pulse")]
        assert u.name.is_unique and len(u)==a.n
        i=times[times.id==a.id]
        assert i.name.is_unique
        idx=["program","sca"]
        for field,centred in [("prediction","centred"),("mag","measured")]:
            z=u[field]-u.groupby(idx)[field].transform("mean")
            np.testing.assert_allclose(z,u[centred],atol=2.e-8)
        x,y=u.centred.values,u.measured.values
        np.testing.assert_allclose(x@y/(x@x),a.slope,atol=2.e-7)
        np.testing.assert_allclose([np.mean(y**2),np.mean((y-x)**2),np.mean((y+x)**2)],
                                   [a.null,a.forecast,a.reverse],atol=2.e-10)
        ref=scores[scores.id.eq(a.id)&scores.comparable&scores.role.eq("control")]
        assert len(ref)==a.controls
        np.testing.assert_allclose(np.sqrt(np.mean(ref.slope**2)),a.field_error)
        passed=a.adequate and a.omissions_ok and a.min_drop>0 and a.slope>3*a.scale and a.slope>a.maximum and a.minimum_gain>0
        assert bool(a.passed)==bool(passed)
        assert bool(a.contradiction)==bool(a.adequate and a.slope<=0 and a.scale<.2 and a.omissions_ok)
    assert (D/"additional-forecast.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def check_radius():
    p=read("radius_inputs")
    assert p.anchor.sum()==188 and p.id.is_unique
    r=read("radius_bounds")
    assert len(r)==80 and r.worst.max()<=.5
    assert set(r.id)==set(p[~p.anchor].id)
    assert (r.lower<=r.upper).all() and (r.outside==(r.lower>.5)).all()
    assert set(r.omitted)==set(range(19))
    assert (r.groupby("id").outside.all().sum()==2)
    assert (r.groupby("id").outside.any().sum()==2)
    assert r.nodes.min()>0
    for chip,x in r.groupby("omitted"):
        q=p[p.anchor&p.det.ne(chip)]
        assert x.anchors.eq(len(q)).all()
        for a in x.drop_duplicates("step").itertuples():
            assert a.dra_min<a.example_x<a.dra_max and a.ddec_min<a.example_y<a.ddec_max
            b=q.ra-a.example_x/(3600*np.cos(np.deg2rad(-69.5)))
            dec=q.dec-a.example_y/3600
            h=np.sin(np.deg2rad(dec-q.roman_dec)/2)**2+np.cos(np.deg2rad(dec))*np.cos(
                np.deg2rad(q.roman_dec))*np.sin(np.deg2rad(b-q.roman_ra)/2)**2
            np.testing.assert_allclose(7200*np.rad2deg(np.arcsin(np.sqrt(h))).max(),a.worst,atol=5.e-6)


def check_red():
    flux=read("intensity")
    ids(flux,read("guide").id)
    assert flux.control.sum()==52 and flux.proposal.sum()==4
    for tag in ("I","late","early"):
        np.testing.assert_allclose(flux[tag+"_change"]/flux[tag+"_base"],flux[tag+"_fraction"])
    np.testing.assert_allclose(flux.relative*flux.mean_ratio,flux.variable)
    assert (flux.late_error+1.e-10>=abs(flux.early_fraction-flux.late_fraction)).all()
    frames=read("red_frames")
    assert frames.fileSetName.is_unique and frames.eligible.sum()==244
    times=read("red_times")
    assert set(times.name)==set(frames[frames.eligible].fileSetName) and times.name.is_unique
    hashes(times.header)
    inventory=read("red_catalogues")
    hashes(inventory.sha256)
    assert set(times.name)==set(inventory.name) and inventory.name.is_unique
    s=read("red_scores")
    assert not s.duplicated(["id","row"]).any()
    np.testing.assert_array_equal(s[["used","outside","unmatched","duplicate","flag","photometry","zero_point"]].sum(axis=1),
                                  s.id.map(times.groupby("id").size()))
    z=read("red_results")
    ids(z,flux[flux.proposal].id)
    hashes(z.codes_sha256)
    observations=read("red_series")
    omitted=read("red_omissions")
    for a in z.itertuples():
        d=observations[observations.id.eq(a.id)]
        pulse=d[d.role=="pulse"].set_index("name").relative_mag
        assert len(pulse)==a.n and pulse.index.is_unique
        rival=d[d.rival].set_index("name").relative_mag
        delta=(pulse-rival).dropna()
        assert len(delta)==a.common
        np.testing.assert_allclose(np.median(10**(.4*delta)),a.ratio,atol=1.e-7)
        np.testing.assert_allclose(a.amplitude/(1+a.ratio),a.blend)
        u=s[s.id.eq(a.id)&s.similar]
        assert len(u[u.role=="control"])==a.controls
        np.testing.assert_allclose(u[u.role!="pulse"].amplitude.max(),a.maximum)
        if a.stable:
            assert omitted[omitted.id.eq(a.id)&omitted.role.eq("pulse")].fit.all()
        for pct in (20,40):
            err=np.linalg.norm([a.scale,a.ground_err,a.amplitude*pct/100])
            np.testing.assert_allclose(err,getattr(a,"scale"+str(pct)))
            assert bool(getattr(a,"suggestive"+str(pct)))==bool(a.stable and a.unique and a.difference>2*err)
    assert (D/"dilution.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def links():
    for doc in D.glob("*.md"):
        for url in re.findall(r"\]\(([^)\s]+)\)",doc.read_text(encoding="utf8")):
            if not url.startswith(("http://","https://","#")):
                assert (D/url.split("#")[0]).is_file(),(doc.name,url)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--case",action="store_true",help="Only check ground and WFI11 evidence")
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O so the checks execute")
    p=check_ground()
    check_case()
    if not args.case:
        check_field(p)
        check_assignments()
        check_supplements()
        check_missed()
        check_primary()
        check_controls()
        check_names()
        check_maps()
        check_forecast()
        check_radius()
        check_red()
        links()
    print("Verified ground sample and 864 WFI11 exposures"+("" if args.case else
          ", plus all 18 detectors, family ranks, assignment checks and local report links"))
