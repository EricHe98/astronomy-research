"""Apply the fixed processing comparison to the outside and boundary rosters."""
from catalogues import pd,np,CACHE,read,save
from paired import original,contrast,prediction,load_epochs
from optical import prepare_epochs
from outer_download import get
from paired_stress import check,resample,effects


def outside():
    d=original(get("dr3"))
    h=prepare_epochs(get("dr4"))
    main=read("targets")
    q=read("outer")
    assert not q.source_id.isin(main.source_id).any()
    f=read("outer_links")
    assert not f.dr4.dropna().isin(read("links").dr4.dropna()).any()
    q=q.merge(f[["source_id","dr4","unreliable_g_photometry"]],on="source_id",validate="one_to_one")
    q=q.merge(read("field")[["source_id","ipd_frac_multi_peak","bp_rp"]],on="source_id",validate="one_to_one")
    m=pd.read_csv(CACHE/"gaia_dr3_models.csv",dtype={"source_id":str})
    z=q.merge(m,on="source_id",validate="one_to_one",suffixes=("_old",""))
    assert len(z)==len(q)
    earlier_ids=set(original().transit_id)|set(load_epochs().transit_id)
    assert not d.transit_id.isin(earlier_ids).any() and not h.transit_id.isin(earlier_ids).any()
    assert not d.transit_id.isin(h[h.new].transit_id).any()
    old=dict(list(d.groupby("source_id")))
    new=dict(list(h.groupby("dr4")))
    measures=[]
    parts=[]
    for a in z.itertuples():
        b=old[a.source_id]
        t=new.get(a.dr4,h.iloc[:0])
        for method in ["main","numeric","strict"]:
            r=contrast(a,b,t,method)
            measures.append(r)
            if method!="main" or not r["well_sampled"]:
                continue
            c=b[b.main].merge(t[t.old & t.main],on="transit_id",validate="one_to_one",suffixes=("","_dr4"))
            c=c[(c.g_transit_time-c.g_obs_time).abs()*86400<=60].copy()
            assert len(c)==r["shared"]
            c["model"]=prediction(a,c.g_transit_time.to_numpy())
            c["change"]=c.g_mag-c.g_transit_mag
            parts.append(c)
    p=pd.concat(parts,ignore_index=True)
    assert not p.transit_id.duplicated().any()
    s=pd.DataFrame(measures)
    save(s,"outer_checks")
    full=q.merge(s[s.rule.eq("main")],on="source_id",validate="one_to_one")
    pairs=dict(list(p.groupby("source_id")))
    add=pd.DataFrame([check(pairs[a.source_id],a) for a in full[full.well_sampled].itertuples()])
    full=full.merge(add,on="source_id",how="left",validate="one_to_one")
    save(full,"outer_result")
    return full,p


def summarize(full,p):
    groups=[]
    ranges=[]
    omitted=[]
    flags=[]
    for visit,mask in [("outside",full.independent),("other",~full.independent)]:
        q=full[mask].copy()
        # Reuse the identical cluster calculations with index 1..18 for the
        # predetermined rectangular tiles. Leave actual detector ID unaltered on disk.
        q["late_det"]=q.tile
        v=q[q.well_sampled]
        names=["unmatched","known"]
        e=effects(v,group_names=names)
        e["set"]=visit
        groups.append(e)
        for days in [45,90,180]:
            r,j=resample(v,p,days,group_names=names)
            for rows in [r,j]:
                for row in rows:
                    row.update(set=visit)
            ranges.extend(r)
            omitted.extend(j)
        for name in names:
            raw=q[q[name]]
            a=raw[raw.well_sampled]
            intervals=[i for i in ranges if i["group"]==name and i["set"]==visit]
            lower=min(z["crossed_lo"] for z in intervals)
            upper=max(z["crossed_hi"] for z in intervals)
            count=int(a.coefficient_change.lt(0).sum())
            value=a.coefficient_change.median()
            passes=np.nan
            if visit=="outside":
                if name=="unmatched":
                    passes=len(a)>=120 and count>=.8*len(a) and value<=-.33 and upper<-.20
                else:
                    passes=len(a)>=40 and abs(value)<=.10 and lower>-.15 and upper<.15
            flags.append(dict(set=visit,group=name,total=len(raw),n=len(a),drops=count,
                              among_measurable=count/len(a),among_all=count/len(raw),
                              median_change=value,lower=lower,upper=upper,passes=passes))
    save(pd.concat(groups,ignore_index=True),"outer_groups")
    save(pd.DataFrame(ranges),"outer_intervals")
    save(pd.DataFrame(omitted),"outer_omissions")
    result=pd.DataFrame(flags)
    save(result,"outer_gates")
    print(result.round(4).to_string(index=False))
    print("Replication passes:",result[result.set=="outside"].passes.eq(True).all())


if __name__=="__main__":
    summarize(*outside())
