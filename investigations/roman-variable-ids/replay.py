"""Evaluate both tables on exactly four hours of direct photometry per watch."""
from inputs import np,pd,save,read,HERE,json
from score import load_series,summarize
from acquire import historical


def calculate(visit):
    parent = historical(visit)
    base = pd.read_csv(HERE/("direct_"+visit+".csv"))
    previous, neighbours = [],[]
    for label in ["primary","half"]:
        cases = parent[parent["old_"+label]].copy()
        cases["centre"] = cases["old_"+label+"_hjd"]
        cases["optical_depth"] = cases.depth1
        cases["phase"] = label
        for a in cases.itertuples():
            z = load_series(visit,a.ogle)
            v,near = summarize(a,z)
            listed = summarize(a,z,True)[0] if visit=="late" else v
            v.update(listed_hit=listed["hit"],listed_status=listed["status"],listed_frames=listed["n_frames"])
            previous.append(v)
            neighbours.extend(near)
    old = pd.DataFrame(previous)
    save(old,"older_direct_"+visit)
    save(pd.DataFrame(neighbours),"older_neighbours_"+visit)
    columns = ["ogle","det","old_P","old_T0","P","T0","reason"]
    ledger = parent[columns].copy()
    ledger["visit"] = visit
    linked = read("clock_links")
    ledger["has_IV"] = ledger.ogle.isin(linked.loc[linked.survey_IV.ne(""),"ogle"])
    for key,table in [("old",old),("new",base)]:
        selected = table[table.phase.isin(["primary","half"])]
        assert selected.ogle.is_unique
        for field in ["phase","centre","status","drop","hit","bright_hit","sd_hit","reverse_hit","listed_hit"]:
            ledger[key+"_"+field] = ledger.ogle.map(selected.set_index("ogle")[field])
        for name in ["primary","half"]:
            label = ("old_" if key=="old" else "")+name
            assert ledger[key+"_phase"].eq(name).equals(parent[label])
    return ledger


def differences(q,mode,method,cohort,visit):
    old,new = [q[k+"_phase"].isin(["primary","half"] if mode=="either" else ["primary"]) for k in ("old","new")]
    include = np.ones(len(q),bool)
    if cohort=="paired":
        include = old & new
    elif cohort=="same_late":
        include = q.reason.eq("use")
    elif cohort=="with_IV":
        include = q.has_IV
    elif cohort=="same_period":
        include = abs(q.P/q.old_P-1)<=.01
    ok_old = old & q["old_"+method].eq(True)
    ok_new = new & q["new_"+method].eq(True)
    t = pd.DataFrame(dict(det=q.det,total=1,old=old,new=new,a=ok_old,b=ok_new,both=ok_old & ok_new))
    d = t[include].groupby("det").sum().reindex(range(1,19),fill_value=0).to_numpy(float)
    ix = np.random.default_rng(1018).integers(0,18,(10000,18))
    v = d[ix].sum(axis=1)
    n,a,b,c,e,both = d.sum(axis=0).astype(int)
    valid = (v[:,:3]>0).all(axis=1)
    samples = v[valid]
    bands = np.full((2,4),np.nan)
    if len(samples)>=9000:
        p = samples[:,3]/samples[:,1]
        r = samples[:,4]/samples[:,2]
        bands = np.quantile(np.column_stack([p,r,r-p,(samples[:,4]-samples[:,3])/samples[:,0]]),
                            [.025,.975],axis=0)
    fo = c/a if a else np.nan
    fn = e/b if b else np.nan
    return dict(visit=visit,mode=mode,method=method,cohort=cohort,parent=n,old_n=a,new_n=b,
                old_hits=c,new_hits=e,both_hits=both,old_rate=fo,old_low=bands[0,0],old_high=bands[1,0],
                new_rate=fn,new_low=bands[0,1],new_high=bands[1,1],change=fn-fo,
                change_low=bands[0,2],change_high=bands[1,2],per_system=(e-c)/n if n else np.nan,
                per_low=bands[0,3],per_high=bands[1,3],draws=int(valid.sum()))


def main():
    rows,stats,screen = [],[],{}
    for visit in ["early","late"]:
        v = calculate(visit)
        rows.append(v)
        for mode in ["primary","either"]:
            for cohort in ["all","paired","same_late","with_IV","same_period"]:
                for method in ["hit","bright_hit","sd_hit","reverse_hit","listed_hit"]:
                    r = differences(v,mode,method,cohort,visit)
                    stats.append(r)
                    if method=="hit" and cohort=="all":
                        ok = r["change"]>=.10 and r["change_low"]>0 if visit=="late" else (
                            r["change"]>0 and min(r["old_n"],r["new_n"])>=10)
                        screen[visit+"_"+mode] = bool(ok)
                        print(visit,mode,r["old_hits"],"/",r["old_n"],"to",r["new_hits"],"/",r["new_n"],
                              np.round([r["change"],r["change_low"],r["change_high"]],3))
    screen["passed"] = all(screen.values())
    save(pd.concat(rows,ignore_index=True),"paired_watches")
    save(pd.DataFrame(stats),"replay")
    (HERE/"replay.json").write_text(json.dumps(screen,indent=2)+"\n",encoding="utf-8")
    print(screen)


if __name__=="__main__":
    main()
