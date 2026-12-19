"""Reconcile the two calendars and detection rules from compact evidence alone."""
import json
from audit import HERE, read, centres, pd, np


def inventory(v, n, listed, total):
    x = read("sources_"+v)
    assert len(x)==n*18 and x.key.is_unique and x.sources.sum()==total
    assert x.columns_sha256.str.fullmatch("[0-9a-f]{64}").all()
    assert x.kept.between(0, x.sources).all()
    for det, q in x.groupby("det"):
        assert set(q.step)==set(range(n)) and q.listed.sum()==listed
        assert q.sort_values("step").mjd.is_monotonic_increasing
    if v=="late":
        e = read("events")
        mid = x[x.det==11].mjd.to_numpy()
        assert np.abs(mid[None,:]-e.t_mid_mjd.to_numpy()[:,None]).min(axis=1).max()*86400 < 4.32
    return x


def check_flux(v, old, swap=False):
    prefix = "older_" if old else ""
    table = read(("swap_" if swap else "")+prefix+"direct_"+v)
    assert not table.duplicated(["ogle","phase"]).any()
    assert table.visit.eq(v).all()
    assert (table.hit==table.status.eq("pass")).all()
    threshold = np.maximum(.03, 5*table.field_mad.fillna(.003))
    np.testing.assert_allclose(table.threshold,threshold,atol=1e-12)
    assert np.array_equal(table.hit, (table["drop"]>=threshold)&table.n_controls.ge(20))
    assert np.array_equal(table.sd_hit, table.hit & (table["drop"]>=5*table.field_sd))
    if swap:
        return table
    near = read(prefix+"neighbours_"+v)
    assert (near.filter(regex="_frames$").sum(axis=1)==near.exposures).all()
    picked = near[near.nearest].copy()
    assert len(picked)==len(table)-table.status.eq("no reference").sum()
    use = table.merge(picked,on=["ogle","phase"],validate="one_to_one",suffixes=("","_row"))
    assert len(use)==len(picked)
    assert (use.position==use.row).all() and (use.sep_row<=.5).all()
    covered = np.ones(len(use),bool)
    for band in ["before","centre","after"]:
        good = use[band+"_n"]
        covered &= (good>=10)&(2*good>=use["available_"+band])
    # 'centre' in the window table is a time. The component table stores flux.
    raw = 1-use.centre_row/np.minimum(use.before,use.after)
    np.testing.assert_allclose(use.raw,raw,atol=1e-12,equal_nan=True)
    np.testing.assert_allclose(use["drop"],raw-use.bias,atol=1e-12,equal_nan=True)
    assert (use.status=="coverage").equals(pd.Series(~covered,index=use.index))
    assert (use.status.eq("controls")== (covered & use.n_controls.lt(20))).all()
    return table


def schedules(v, new, old):
    base = read("forecasts").query("visit==@v and status=='eligible'")
    links = read("clock_links").query("link_status=='linked' and old_P>=2")
    parent = base.merge(links[["ogle","old_P","old_T0"]],on="ogle",validate="one_to_one")
    ledger = read("paired_watches").query("visit==@v")
    assert set(parent.ogle)==set(ledger.ogle) and ledger.ogle.is_unique
    for name, q, times in [("new",new,base),("old",old,parent)]:
        expect = {}
        for a in times.itertuples():
            p,t = (a.old_P,a.old_T0) if name=="old" else (a.P,a.T0)
            for phase, f in [("primary",0),("half",.5),("minus",-.25),("plus",.25)]:
                if name=="old" and f in (-.25,.25):
                    continue
                when = centres(a.start,a.end,p,t,f)
                if when is not None:
                    expect[a.ogle,phase] = when
        assert set(zip(q.ogle,q.phase))==set(expect)
        for row in q.itertuples():
            assert abs(expect[row.ogle,row.phase]-row.centre)<2e-8
    return set(parent.ogle)


def compare(v, new, old, parent, swap):
    tests = read("swap_tests_"+v) if swap else read("direct_tests").query("visit==@v")
    main = tests[(tests.rule=="hit") & (tests.test==("primary" if swap else "all"))].iloc[0]
    a = new[new.phase=="primary"]
    b = new[new.phase.isin(["minus","plus"])]
    assert (len(a),a.hit.sum(),len(b),b.hit.sum())==(main.n,main.hits,main.m,main.other_hits)
    exceptions = {("OGLE-LMC-ECL-12946","plus")} if swap and v=="late" else set()
    assert set(zip(b.loc[b.hit,"ogle"],b.loc[b.hit,"phase"]))==exceptions
    assert not a.reverse_hit.any()
    if not swap:
        c = read("field_controls").query("visit==@v and group=='primary'").iloc[0]
        good = a[a.n_controls>=20]
        assert good.n_controls.sum()==c.total and good.control_hits.sum()==c["flags"]
        assert main.gain_low>0 and main.gain>=.15 and main.rate-c.rate>=.1
    summary = read("replay").query("visit==@v and cohort=='all' and method=='hit'")
    for mode in ["primary","either"]:
        phases = ["primary"] if mode=="primary" else ["primary","half"]
        t = tests[(tests.test=="historical_"+mode)&(tests.rule=="hit")].iloc[0] if swap else (
            summary[summary["mode"]==mode].iloc[0])
        earlier,later = [q[q.phase.isin(phases)&q.ogle.isin(parent)] for q in [old,new]]
        observed = len(earlier),earlier.hit.sum(),len(later),later.hit.sum()
        expected = (t.m,t.other_hits,t.n,t.hits) if swap else (t.old_n,t.old_hits,t.new_n,t.new_hits)
        assert observed==expected
        diff = later.hit.mean()-earlier.hit.mean()
        assert abs(diff-(t.gain if swap else t.change))<1e-10
        if not swap:
            assert (diff>=.1 and t.change_low>0) if v=="late" else (
                diff>0 and min(len(earlier),len(later))>=10)
        print(v, "controls first" if swap else "original", mode, tuple(map(int,observed)))


def ranks():
    results = read("ranking")
    trace = read("rank_trace")
    p = read("direct_primaries")
    for v in ["early","late"]:
        x = p[(p.visit==v)&p.classification.isin(["strong","weak"])]
        r = results[(results.visit==v)&(results.method=="hit")&(results.cohort=="all")].iloc[0]
        z = trace[(trace.visit==v)&(trace.method=="hit")&(trace.cohort=="all")]
        assert len(x)==len(z)==r.n and x.optical_contrast.ge(.05).sum()==r.budget
        for key, feature in [("shape","optical_contrast"),("depth","optical_depth")]:
            positive = x.loc[x.hit,feature].to_numpy()[:,None]
            negative = x.loc[~x.hit,feature].to_numpy()[None,:]
            area = (positive>negative).mean()+.5*(positive==negative).mean()
            assert abs(area-r["area_"+key])<1e-12
            assert z[key+"_total"].iloc[int(r.budget)-1]==r[key+"_hits"]
            assert z[key+"_total"].iloc[-1]==r.hits


def main():
    frames = read("image_inventory")
    assert len(frames)==355 and (frames.group!=3).sum()==353
    results = read("locations")
    assert results.groupby("visit").passed.sum().to_dict()=={"early":2,"late":16}
    for v,n,listed,total in [("early",216,216,398970614),("late",648,579,1205863857)]:
        inventory(v,n,listed,total)
        new,old = [check_flux(v,k) for k in [False,True]]
        parent = schedules(v,new,old)
        compare(v,new,old,parent,False)
        alt,prev = [check_flux(v,k,True) for k in [False,True]]
        compare(v,alt,prev,parent,True)
    ranks()
    assert json.loads((HERE/"replay.json").read_text())["passed"]
    assert all(json.loads((HERE/"replication.json").read_text())["both"].values())
    print("Direct photometry, calendar, controls, images and ranking totals agree.")


if __name__=="__main__":
    main()
