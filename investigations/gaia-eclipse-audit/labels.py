"""Join DR4 labels only after the measurements and decisions exist."""
from catalogues import FILES,np,pd,read,save,tap

SELECT=("SELECT f.source_id,f.phot_variable_best_class,f.phot_variable_flag,"
        "f.phot_variable_score,f.has_epoch_astrometry,e.frequency AS dr4_frequency,"
        "e.frequency_error AS dr4_frequency_error,e.global_ranking AS dr4_rank,"
        "s.phot_g_corr_ipd,s.phot_g_corr_exf,s.phot_g_n_obs_excl_epsl,"
        "s.phot_g_scanangle_ampl24,s.phot_g_scanangle_ampl24_over_error,"
        "s.phot_g_freq,s.phot_g_freq_fap "
        "FROM gaiadr4.all_source_flags AS f "
        "LEFT OUTER JOIN gaiadr4.vari_eclipsing_binary AS e ON f.source_id=e.source_id "
        "LEFT OUTER JOIN gaiadr4.spurious_signal AS s ON f.source_id=s.source_id "
        "WHERE f.source_id IN (")


def main():
    assert len(read("joint"))==225 and len(read("axis_results"))==294
    assert len(read("outer_gates"))==4
    parts=[]
    for roster,link in [("targets","links"),("outer","outer_links")]:
        t=read(roster)
        t=t[["source_id","unmatched","primary","known","positive","period","global_ranking"]]
        x=t.merge(read(link)[["source_id","dr4","status"]],on="source_id",validate="one_to_one")
        x["set"]=roster
        parts.append(x)
    targets=pd.concat(parts,ignore_index=True)
    ids=sorted(targets.dr4.dropna().unique())
    out=[]
    for j in range(0,len(ids),60):
        q=SELECT+",".join(ids[j:j+60])+")"
        t=tap(f"outcomes{j}.csv",q).rename(columns={"source_id":"dr4"})
        out.append(t)
        print(j,len(t),flush=True)
    a=pd.concat(out,ignore_index=True)
    assert set(a.dr4)==set(ids) and a.dr4.is_unique
    r=targets.merge(a,on="dr4",how="left",validate="many_to_one")
    r["listed"]=r.dr4_frequency.notna()
    r["period_ratio"]=1/(r.dr4_frequency*r.period)
    r["same_period"]=r.period_ratio.sub(1).abs().le(.01)
    r["half_or_double"]=r.period_ratio.div(.5).sub(1).abs().le(.01)|r.period_ratio.div(2).sub(1).abs().le(.01)
    save(r,"dr4_labels")
    save(pd.DataFrame(FILES.values()),"label_sources")
    for which,g in r.groupby("set"):
        for k in ["unmatched","known","primary","positive"]:
            v=g[g[k]]
            print(which,k,len(v),v.dr4.notna().sum(),v.listed.sum(),v.same_period.sum(),v.half_or_double.sum())


if __name__=="__main__":
    main()
