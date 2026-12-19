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
        links()
    print("Verified ground sample and 864 WFI11 exposures"+("" if args.case else
          ", plus all 18 detectors, family ranks, assignment checks and local report links"))
