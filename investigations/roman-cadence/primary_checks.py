"""Post-selection stress test at fixed positions and frequencies, including period substitutions."""
from align import path
from scan import population,frequencies
from stability import evaluate,remove
from clockfit import fit
from sensitivity import weak
from windows import np,pd,save,read

TAU=2*np.pi


def phase(q):
    return np.arctan2(q["primary_sin"],q["primary_cos"])/TAU


def measured(key,visit,row,f,g,model):
    with np.load(path(key,visit)) as z:
        k=np.flatnonzero(z["row"]==row).item()
        t,y,e=z["time"],z["mag"][:,k],z["err"][:,k]
    good=np.isfinite(y+e)
    step=np.flatnonzero(good)
    out=evaluate(t[good],y[good],e[good],f,g,None,step,model)
    if visit=="late":
        x,_,w,_=fit(t[good],y[good],e[good],f,g)
        if model=="cycle":
            _,x=remove(y[good],x,t[good],step%108,w)
        # Project the primary pair against the trend, harmonics and secondary.
        out["leverage"]=weak(np.roll(x,-4,axis=1),w)
    return out


def variation(key,row,f,g,original):
    d={}
    errors=dict(original=original)
    models=[]
    for tag in ("all","cycle"):
        fit=measured(key,"late",row,f,g,tag)
        models.append(fit)
        d[tag+"_primary"]=fit["primary"]
        d[tag+"_phase"]=phase(fit)
        d[tag+"_condition"]=fit["condition"]
        d[tag+"_leverage"]=fit["leverage"]
        for mode in ("half","two","cycle","reg"):
            errors[tag+"_"+mode]=fit.get("primary_"+mode,np.nan)
    errors["shift"]=np.hypot(*(models[0]["primary_"+k]-models[1]["primary_"+k] for k in ("cos","sin")))
    d["retained"]=d["cycle_leverage"]/d["all_leverage"]
    d.update(errors)
    d["stable"]=np.all(np.isfinite(list(errors.values()))) and max(a["condition"] for a in models)<1.e4
    d["error"]=max(errors.values()) if d["stable"] else np.nan
    d["weakest"]=min(a["primary"] for a in models)
    d["weak_score"]=d["weakest"]/d["error"]
    return d


def run():
    periods=read("targets").set_index("id")
    base={s.id:frequencies(s) for s in population().itertuples()}
    p=read("positions").query("repeat")
    trials=read("mispaired").query("repeat")
    candidates=read("stars_late").set_index("id")
    off=read("images_late").hjd.iloc[0]-read("images_early").hjd.iloc[0]
    data=[]
    for incorrect,t in [(False,p),(True,trials)]:
        for a in t.itertuples():
            key=a.id
            name=a.donor if incorrect else key
            f,g=base[name]
            period=periods.loc[name]
            common=dict(id=key,clock=name,role="other" if incorrect else "optical",f=f,g=g,
                        gap=off,donor_shift=a.shift if incorrect else 0)
            d=variation(key,a.late_best_row,f,g,a.late_primary/a.late_score)
            assert np.isclose(d["all_primary"],a.late_primary,rtol=1.e-6,atol=1.e-8)
            short=measured(key,"early",a.early_best_row,f,g,"all")
            assert np.isclose(short["primary"],a.early_primary,rtol=1.e-6,atol=1.e-8)
            d["early_phase"]=phase(short)
            d["early_scale"]=1/(a.early_score*TAU)
            d["period_scale"]=off*period.e/period.p**2
            for tag in ("all","cycle"):
                d[tag+"_change"]=(d[tag+"_phase"]+off*f-d["early_phase"]+.5)%1-.5
            d["max_drift"]=max(abs(d[k+"_change"]) for k in ("all","cycle"))
            d["scale"]=np.linalg.norm([d["period_scale"],d["early_scale"],d["error"]/(TAU*d["weakest"]),.001])
            d["amplitude_pass"]=d["weak_score"]>=6
            d["phase_pass"]=d["max_drift"]<.10 and d["scale"]<.05
            d["both"]=d["amplitude_pass"] and d["phase_pass"]
            data.append(dict(**common,**d))
            if not incorrect and a.lost_repeat:
                original=candidates.loc[key]
                common["role"]="initial"
                d=dict(status=original.status)
                if original.status=="fit":
                    d.update(variation(key,original.row,f,g,original.primary_err))
                data.append(dict(**common,**d))
    out=pd.DataFrame(data)
    for flag in ("amplitude_pass","phase_pass","both"):
        out[flag]=out[flag].astype("boolean")
    save(out,"primary_checks")
    columns=["id","cycle_primary","error","retained","weak_score","max_drift","scale","both"]
    guide=read("selected_positions").merge(out.loc[out.role.eq("optical"),columns],on="id",validate="one_to_one")
    assert len(guide)==len(p)
    save(guide,"guide")
    print(guide.loc[~guide.both,["id","period_h","retained","weak_score","max_drift"]].round(5).to_string(index=False))
    r=out.merge(p[["id","lost_repeat","changed_detector","comparison"]],on="id",validate="many_to_one")
    rows=[]
    for mode,sel in [("optical",r.role.eq("optical")),("other",r.role.eq("other"))]:
        x=r[sel]
        for label,j in [("all",x),("lost",x[x.lost_repeat]),("new_chip",x[x.changed_detector]),
                        ("reserved_lost",x[x.lost_repeat&x.comparison.eq("reserved_detectors")])]:
            rows.append(dict(clock=mode,sample=label,n=len(j),stars=j.id.nunique(),amplitude=j.amplitude_pass.sum(),
                        phase=j.phase_pass.sum(),both=j.both.sum(),median=j.max_drift.median(),
                        worst=j.max_drift.max(),median_scale=j.scale.median()))
    h=pd.DataFrame(rows)
    save(h,"primary_totals")
    print(h.round(4).to_string(index=False))
    print(r[r.lost_repeat&r.role.ne("initial")&~r.both.eq(True)][
          ["id","clock","role","weak_score","max_drift","scale"]].round(5).to_string(index=False))


if __name__=="__main__":
    run()
