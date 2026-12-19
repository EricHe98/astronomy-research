"""Join the two held-out data sets, preserving the locked gates and denominators."""
from catalogues import np,pd,read,save

DRAWS=np.random.default_rng(1018).integers(1,19,size=(10000,18))
WEIGHTS=np.array([(DRAWS==i).sum(axis=1) for i in range(1,19)]).T


def interval(det,flag):
    d=np.asarray(det,dtype=int)
    k=np.asarray(flag,dtype=bool)
    assert len(d)==len(k) and np.isin(d,np.arange(1,19)).all()
    total=np.bincount(d,minlength=19)[1:]
    counts=np.bincount(d[k],minlength=19)[1:]
    num=WEIGHTS@counts
    den=WEIGHTS@total
    ok=den>0
    if not ok.any():
        return [np.nan,np.nan]
    return np.quantile(num[ok]/den[ok],[.025,.975])


def visits(x,rule="nearest"):
    r=read("roman")
    for v in ("late","early"):
        q=r[(r.visit==v)&(r.rule==rule)].set_index("name")
        cols=("available matched clean sep row reference unambiguous isolated used "
              "completeness controls enough_controls control90 control90_stress low_scatter "
              "gap_central covered measured upper measurable quiet large_early contradiction losses").split()
        x=x.join(q[cols].add_prefix(v+"_"),on="name",validate="one_to_one")
    assert x.late_available.all() and x.early_available.notna().all()
    x=x.copy()
    x["infrared"]=x.late_quiet & ~x.early_contradiction
    return x


def table(rule="nearest"):
    g=read("gaia")
    g=g[g.test_box].copy()
    g["name"]="DR3_"+g.source_id
    mods=read("target_models")[["source_id","derived_primary_ecl_depth","derived_primary_ecl_depth_error"]]
    g=g.merge(mods,on="source_id",validate="one_to_one")
    g["relative_depth_error"]=g.derived_primary_ecl_depth_error/g.derived_primary_ecl_depth
    g["model_loss_percent"]=100*(1.-10**(-.4*g.width))
    g["period_h"]=24*g.period
    g["g_loss_percent"]=100*(1.-10**(-.4*g.upper))
    x=visits(g,rule)
    x["r_loss_percent"]=100*(1.-10**(-.4*x.late_upper))
    x["joint"]=x.mismatch & x.infrared
    x["two_tests"]=x.measurable & x.late_measurable
    assert len(x)==225 and x.primary.sum()==51
    return x


def validate(g,o):
    a=g[g.positive]
    b=o[o.positive]
    assert len(a)==53 and len(b)==34
    rows=[]
    for band,x,test,flag,det in [("G",a,"measurable","mismatch","late_det"),
                                 ("F146",b,"late_measurable","late_quiet","det")]:
        t=x[x[test]]
        low,high=interval(t[det],t[flag])
        rows.append(dict(band=band,total=len(x),tested=len(t),wrong=t[flag].sum(),
                         rate=t[flag].mean(),lo=low,hi=high,sufficient=len(t)>=20,
                         acceptable=len(t)>0 and t[flag].mean()<=.10))
    return pd.DataFrame(rows)


def main():
    x=table()
    alt=table("brightest").set_index("source_id").reindex(x.source_id)
    x["brightest_infrared"]=alt.infrared.to_numpy()
    x["changed_match"]=~x.late_row.fillna(-1).eq(alt.late_row.fillna(-1).to_numpy())
    x["both_choices"]=x.joint & x.brightest_infrared
    x["isolated_joint"]=x.joint & x.late_isolated
    x["stress_controls"]=x.joint & x.late_control90_stress.lt(.5*x.width)
    x["no_early_excess"]=x.joint & ~x.early_large_early
    x["reliable_G"]=x.joint & x.unreliable_g_photometry.eq(False)
    x["better_depth"]=x.joint & x.relative_depth_error.le(.5)
    q=read("gaia_checks")
    for m in ["strict","numeric"]:
        sel=q[q.method==m].set_index("source_id")
        x[m+"_joint"]=x.infrared & x.source_id.map(sel.mismatch)
    save(x,"joint")
    s=read("short_check").rename(columns={"ogle":"name","model":"I_model"})
    o=visits(s)
    # Retest positive sensitivity at peak depth and at full folded I width.
    for col in ["depth1","I_model"]:
        lim=o[col]/2
        t=(o.late_clean & o.late_unambiguous & o.late_completeness & o.late_enough_controls &
           o.late_covered & o.late_control90.lt(lim))
        if col=="I_model":
            t=t & o.trained
        o[col+"_tested"]=t
        o[col+"_quiet"]=t & o.late_upper.lt(lim)
    save(o,"positive_roman")
    g=read("gaia")
    checks=validate(g,o)
    save(checks,"calibration")
    print(checks.round(4).to_string(index=False))
    rows=[]
    for threshold in [.1,.15,.2]:
        z=x[x.unmatched & x.width.ge(threshold) & x.phot_g_mean_mag.le(19.5)
            & x.model_type.ne("ELLIPSOIDAL")]
        if threshold==.15:
            assert set(z.source_id)==set(x.loc[x.primary,"source_id"])
        for k in ["measurable","mismatch","late_measurable","late_quiet","infrared","two_tests",
                  "joint","both_choices","isolated_joint","stress_controls","no_early_excess",
                  "reliable_G","better_depth","strict_joint","numeric_joint"]:
            lo,hi=interval(z.late_det,z[k])
            rows.append(dict(threshold=threshold,decision=k,n=int(z[k].sum()),total=len(z),
                             rate=z[k].mean(),lo=lo,hi=hi))
    out=pd.DataFrame(rows)
    save(out,"sensitivity")
    result=out[(out.threshold==.15)&(out.decision=="joint")].iloc[0]
    passed=(result.n>=17 and result.lo>.2 and checks.sufficient.all() and checks.acceptable.all())
    print(out[out.threshold==.15].round(4).to_string(index=False))
    print("Composite passes:",bool(passed))
    keep=["primary","measurable","mismatch","late_measurable","late_quiet",
          "early_measurable","early_contradiction","joint"]
    by_detector=x[x.primary].groupby("late_det")[keep].sum().reindex(range(1,19),fill_value=0)
    save(by_detector.reset_index(),"detectors")


if __name__=="__main__":
    main()
