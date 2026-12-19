"""Offline consistency checks and evidence hashes. Does not query any archive."""
import argparse
from hashlib import sha256
from catalogues import HERE,np,pd,read


def digest(path):
    data=path.read_bytes()
    if path.suffix!=".png":
        data=data.replace(b"\r\n",b"\n")
    return sha256(data).hexdigest()


def hashes(seal=False):
    files=sorted(p for p in HERE.iterdir() if p.suffix in [".csv",".png",".py",".txt"])
    rows=[digest(p)+"  "+p.name for p in files]
    path=HERE/"SHA256SUMS"
    if seal:
        path.write_text("\n".join(rows)+"\n",encoding="utf-8",newline="\n")
    expected=path.read_text(encoding="utf-8").splitlines()
    assert rows==expected,sorted(set(rows)^set(expected))[:8]
    print("PASS",len(rows),"analysis, dependency and evidence checksums")


def records():
    f=read("field")
    x=read("targets")
    o=read("outer")
    assert len(f)==2029 and f.in_period.sum()==604
    assert f.source_id.is_unique and x.source_id.is_unique and o.source_id.is_unique
    assert not o.source_id.isin(x.source_id).any()
    assert (len(x),x.test_box.sum(),x.unmatched.sum(),x.primary.sum(),x.known.sum())==(294,225,191,51,72)
    assert (len(o),o.unmatched.sum(),o.known.sum())==(440,327,113)
    z=f[f.in_period & f.variable_sep.gt(2)]
    assert set(z.source_id)==set(x[x.unmatched].source_id)|set(o[o.unmatched].source_id)
    assert set(read("links").dr4.dropna()).isdisjoint(read("outer_links").dr4.dropna())
    for file,n,total in [("dr3_files",294,9980),("gaia_files",293,19616),
                         ("astrometry_files",293,20914),("outer_files_dr3",440,15610),
                         ("outer_files_dr4",437,28730)]:
        a=read(file)
        assert len(a)==n and a.source_id.is_unique and a.n.sum()==total
        assert a.sha256.str.fullmatch("[a-f0-9]{64}").all()
        assert a.groupby("batch").sha256.nunique().eq(1).all()
    assert len(read("ogle_widths"))==64 and len(read("image_inventory"))==10
    assert len(read("dr4_labels"))==734
    print("PASS roster, disjoint source identities and archive counts")


def pairing():
    i=read("processing")
    j=read("outer_result")
    t=read("paired").query("rule=='main'")
    assert t.shared.sum()==8223 and not t.dt_failed.sum() and not j.dt_failed.sum()
    assert set(t[t.well_sampled].source_id)==set(i.source_id)
    for v in [t.reset_index(drop=True),j]:
        ok=(v.shared.ge(20)&v.fraction.ge(.7)&v.blocks.ge(4))
        if "width" not in v:
            v=v.merge(read("targets")[["source_id","width"]],on="source_id",how="left",sort=False)
        assert (v.well_sampled==(ok & v.sampled_width.ge(.5*v.width))).all()
    u=j[j.independent & j.well_sampled]
    for sample,n,pairs,smaller,ratio in [
        (i[i.unmatched],169,4668,164,.4732),(u[u.unmatched],208,6164,203,.3907),
        (i[i.known],67,2146,35,.9989),(u[u.known],77,2520,43,.9978)]:
        assert len(sample)==n and sample.shared.sum()==pairs
        assert sample.coefficient3.gt(0).all()
        np.testing.assert_allclose(sample.coefficient4/sample.coefficient3,sample.ratio)
        assert (sample.coefficient4.abs()<sample.coefficient3.abs()).sum()==smaller
        assert abs(sample.ratio.median()-ratio)<.000051
    z=read("outer_gates").query("set=='outside'")
    assert len(z)==2 and z.passes.eq(True).all()
    q=read("outer_intervals").query("set=='outside'")
    assert q[q.group=="unmatched"].crossed_hi.max()<-.2
    assert q[q.group=="known"].crossed_lo.min()>-.15 and q[q.group=="known"].crossed_hi.max()<.15
    m=read("matched_checks").query("variant=='all' and match")
    assert len(m)==22 and m.difference.lt(0).sum()==21
    print("PASS original and outside paired results, including counterexamples")


def directions():
    a=read("axis_results")
    assert len(a)==294 and a.source_id.is_unique
    for g,n,r in [("extension",23,.281),("primary",11,.433),("known",10,.204)]:
        v=a[a[g]&a.eligible]
        assert len(v)==n and abs(v.r.median()-r)<.0006
    x=read("axis_permutations").query("group=='extension'").iloc[0]
    assert (x.possible,x["tail"],x.conditional,x.conditional_tail)==(82944,192,41472,96)
    assert np.isclose(x.exact_p,x.conditional_p)
    print("PASS directional samples and complete shuffle counts")


def widths():
    g=read("gaia").query("positive")
    x=read("joint").query("primary")
    o=read("positive_roman").query("positive")
    r=read("roman").query("rule=='nearest'")
    for key,n,used in [(("early","Gaia"),172,34259),(("early","OGLE"),42,7442),
                       (("late","Gaia"),225,133342),(("late","OGLE"),64,34097)]:
        v=r[(r.visit==key[0])&(r.type==key[1])]
        assert v.available.sum()==n and v.used.sum()==used
    assert (len(g),g.measurable.sum(),g.mismatch.sum())==(53,8,0)
    assert (len(o),o.late_measurable.sum(),o.late_quiet.sum(),o.infrared.sum())==(34,21,5,4)
    assert (o.I_model_tested.sum(),o.I_model_quiet.sum())==(20,3)
    assert o.loc[o.late_quiet & o.early_contradiction,"name"].tolist()==["OGLE-LMC-ECL-47782"]
    assert (len(x),x.measurable.sum(),x.mismatch.sum())==(51,16,1)
    assert (x.late_measurable.sum(),x.late_quiet.sum(),x.two_tests.sum())==(38,37,14)
    assert x.early_measurable.sum()==32 and x.early_contradiction.sum()==0
    assert (x.joint==(x.mismatch & x.late_quiet & ~x.early_contradiction)).all()
    assert x.loc[x.joint,"source_id"].tolist()==["4657953055443733760"]
    assert x.changed_match.sum()==7 and x.both_choices.sum()==1
    assert x.strict_joint.sum()==2 and x.numeric_joint.sum()==1
    c=read("calibration")
    assert not (c.sufficient & c.acceptable).any()
    d=read("sensitivity").query("decision=='joint'")
    assert list(d.total)==[120,51,26] and d.n.eq(1).all() and d.lo.eq(0).all()
    print("PASS all dates and primary outcomes, including both failed calibration tests")


def outcomes():
    a=read("dr4_labels")
    assert a.source_id.is_unique and a.dr4.dropna().is_unique
    v=a[a.unmatched & a.dr4.notna()]
    c=a[a.known & a.dr4.notna()]
    assert len(v)==515 and v.phot_variable_best_class.eq("ECL").sum()==3
    assert not v.listed.any() and v.phot_variable_flag.eq("VARIABLE").sum()==261
    assert (len(c),c.listed.sum(),c.same_period.sum(),c.half_or_double.sum())==(184,126,111,11)
    print("PASS separate DR4 classifications and published orbital solutions")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--seal",action="store_true",help="Update evidence hashes after review")
    a=p.parse_args()
    records()
    pairing()
    directions()
    widths()
    outcomes()
    hashes(a.seal)
