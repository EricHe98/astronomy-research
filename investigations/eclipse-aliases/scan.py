"""Adversarial checks for scan-angle effects, colour disagreement and 4/P."""
import ast
from cutouts import read
from census import pd,np,save,SOURCES
from release4 import table
from seasons import original_gaia,valid,archive_series,examine,review
from phase import score_series
from duration import STAR


def diagnosed():
    ids=",".join(sorted(read("season_roster").source_id))
    d=table("SELECT * FROM gaiadr4.spurious_signal WHERE source_id IN ("+ids+")","scan4")
    assert len(d)==65 and d.source_id.is_unique
    save(pd.DataFrame(SOURCES),"scan_sources")
    return d.merge(read("season_roster"),on="source_id",validate="one_to_one").sort_values("source_id")


def main():
    d=diagnosed()
    epochs=original_gaia()
    af=np.stack(epochs.phot_ccd_proc_flags.map(ast.literal_eval))[:,1:10]
    assert af.shape==(len(epochs),9)
    epochs["clean"]=(af==0).all(axis=1)&epochs.g_n_obs.ge(8)&((epochs.transit_proc_flags&0xfc80)==0)
    # Retain AF flags for the check. BP and RP have separate and larger windows.
    rows=[]
    stress=[]
    for a in d.itertuples():
        e=epochs[epochs.source_id.eq(a.source_id)]
        for tag,z in archive_series(a,epochs):
            if tag not in ["G","I"]:
                continue
            cases=[(tag,z)]
            if tag=="G":
                zclean=e[e.clean][["t","y","e"]].to_numpy()
                cases.append(("clean_G",zclean))
                stress.append(examine(a,"G",zclean)[0])
            for name,q in cases:
                t,y,s=valid(q)
                key=dict(ogle=a.ogle,role=a.role,channel=name,n=len(t),dip_frequency=2/a.first,
                         gls=a.phot_g_freq,gaia_used=a.phot_g_n_obs,model_mag=a.phot_g_scanangle_ampl24,
                         ipd_corr=a.phot_g_corr_ipd,excess_corr=a.phot_g_corr_exf)
                r,_=score_series(t,y,s,a.first,a.second)
                h,_=score_series(t,y,s,a.first/2,a.first/4)
                rows.append(dict(key,reason=r["reason"],winner=r.get("winner"),gain=r.get("gain"),
                                 flat=r.get("flat"),full=r.get("gaia_one"),half=r.get("gaia_half"),
                                 quarter=h.get("ogle_one"),published=r.get("ogle_one")))
    v=pd.DataFrame(rows)
    save(v,"scan_tests")
    test=pd.DataFrame(stress)
    save(test,"clean_g")
    s=read("season_scores")
    counts,decision=review(pd.concat([s[~s.band.eq("G")],test],ignore_index=True))
    save(counts,"clean_controls")
    save(decision,"clean_decision")
    print(counts[counts.paired.eq("all")].to_string(index=False))
    print(decision[decision.ogle.eq(STAR)].to_string(index=False))
    g=epochs[epochs.source_id.eq(d.loc[d.ogle.eq(STAR),"source_id"].iat[0])].sort_values("t")
    fields="source_id transit_id t g_mag e g_n_obs clean transit_proc_flags phot_ccd_proc_flags bp_mag bp_flux bp_flux_error rp_mag rp_flux rp_flux_error".split()
    save(g[fields],"smc_transits")
    z=read("hour_pairs")
    colors=[]
    for a in z[(z.ogle==STAR)&(z.band=="G")&z.use].itertuples():
        i,j=[g.iloc[np.argmin(abs(g.t-t))] for t in (a.t1,a.t2)]
        assert max(abs(i.t-a.t1),abs(j.t-a.t2))<1.e-7
        info=dict(t1=i.t,t2=j.t,hours=a.hours,G=a.change,G_err=a.pair_error,
                  A=a.A,B=a.B,clean=i.clean and j.clean,year=a.year)
        for k in ["bp","rp"]:
            diff=j[k+"_mag"]-i[k+"_mag"]
            err=1.0857362*np.hypot(i[k+"_flux_error"]/i[k+"_flux"],j[k+"_flux_error"]/j[k+"_flux"])
            info[k]=diff
            info[k+"_err"]=err
        colors.append(info)
    save(pd.DataFrame(colors),"smc_colours")
    print(v[v.ogle.eq(STAR)].round(5).to_string(index=False))
    print(v[v.role.ne("control")&v.channel.eq("clean_G")].groupby("winner",dropna=False).size())


if __name__=="__main__":
    main()
