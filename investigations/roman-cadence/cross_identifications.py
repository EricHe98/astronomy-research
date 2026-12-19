"""Create a compact cross-reference for human review. Keep every component decision."""
from windows import read,save,np,pd
from counterpart_images import FOUR


def include(q,names):
    return q[q.id.isin(FOUR)][["id",*names]].set_index("id").loc[FOUR]


def package():
    g=read("guide")
    data=include(g,["ra","dec","I","V","period_h","period_err_s","comparison","changed_detector",
                    "late_det","late_ra","late_dec","late_n","late_AB","late_primary","early_det","early_ra",
                    "early_dec","early_n","early_AB","early_primary","offset","max_drift","retained"])
    prior=read("counterpart_pairs")
    c=include(prior[prior.blank&prior.frac.le(.01)],["source","line","roman_h","roman_err_h","frac","flags","sep"])
    original=read("position_prior")
    roman=include(original[original.release.eq("Cao")&original.consistent],
                  ["ra","dec","late","early"]).add_prefix("prior_")
    check=include(read("reviewed_positions"),["late_error","early_error","late_revised","early_revised","robust"])
    ground=include(read("counterpart_phases"),["n","seasons","residual","adopted","either_contradiction"])
    extra=include(read("additional_results"),["n","slope","scale","passed","contradiction"]).add_prefix("other_")
    out=pd.concat([c,roman,data,check,ground,extra],axis=1).reset_index()
    assert out.id.to_list()==FOUR and len(out)==4
    out["period_difference_s"]=3600*(out.roman_h-out.period_h)
    out["combined_s"]=np.hypot(out.period_err_s,3600*out.roman_err_h)
    out["east_arcsec"]=(out.late_ra-out.ra)*np.cos(np.deg2rad(out.dec))*3600
    out["north_arcsec"]=(out.late_dec-out.dec)*3600
    out["astrometric_match"]=out[["prior_late","prior_early"]].max(axis=1).le(.10)
    for date in ("late","early"):
        x=read("counterpart_maps_"+date)
        assert len(x)==16 and not x.duplicated(["id","model","jump"]).any()
        for label,subset in [("strict",x[~x.jump]),("jump",x[x.jump])]:
            tab=subset.groupby("id").agg(location=("location","all"),control=("control","all"),
                      farthest=("to_anchor","max"),error_max=("error","max"),rival=("rival_ratio","max"),
                      passed=("passed","all"))
            out=out.join(tab.add_prefix(date+"_"+label+"_"),on="id",validate="one_to_one")
    cols=[v+"_"+m+"_passed" for v in ("late","early") for m in ("strict","jump")]
    out["images"]=out[cols].all(axis=1)
    out["complete"]=out.images&out.robust&out.astrometric_match&~out.either_contradiction&~out.other_contradiction
    sites=[v+"_"+m+"_location" for v in ("late","early") for m in ("strict","jump")]
    out["stable_location"]=out[sites].all(axis=1)
    # After seeing the short maps, distinguish a competing peak from a missing displacement test.
    opposed=out.either_contradiction|out.other_contradiction|~out.stable_location
    out["assessment"]=np.select([out.complete,opposed],
                                ["probable","inconclusive"],default="suggestive")
    save(out,"cross_identifications")
    print(out[["id","source","robust","either_contradiction",*cols,"complete"]].to_string(index=False))


if __name__=="__main__":
    package()
