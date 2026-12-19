"""How much secondary sensitivity survives correlated noise and repeating pointings?"""
from stability import evaluate,remove
from clockfit import fit
from align import path
from windows import np,pd,save,read


def weak(x,w):
    """Least sensitive phase after projecting against every nuisance column."""
    a=x*np.sqrt(w[:,None])
    z,b=a[:,:-2],a[:,-2:]
    residual=b-z@np.linalg.lstsq(z,b,rcond=1.e-10)[0]
    return np.linalg.svd(residual,compute_uv=False)[-1]/np.sqrt(w.sum()/2)


def sensitivity(a,alternate=False):
    out=dict(id=a.id,status=a.status)
    if a.status!="fit":
        return out
    if a.n<400 or a.hours<16:
        return dict(out,status="coverage")
    if not np.isfinite(a.second_err):
        return dict(out,status="few_controls")
    with np.load(path(a.id,"late")) as z:
        j=np.flatnonzero(z["row"]==a.row if alternate else z["role"]=="target").item()
        yy,ee=z["mag"][:,j],z["err"][:,j]
        step=np.flatnonzero(np.isfinite(yy+ee))
        y,e,t=yy[step],ee[step],z["time"][step]
    assert len(y)==a.n
    x,b,w,r=fit(t,y,e,a.f,a.g)
    z,xc=remove(y,x,t,step%108,w)
    xc[:,0]=0.
    out.update(direct=weak(x,w),after=weak(xc,w),groups=len(np.unique(step//108)))
    out["retained"]=out["after"]/out["direct"]
    if out["groups"]<3 or min(out["direct"],out["after"])<1.e-6:
        return dict(out,status="degenerate")
    estimates=[]
    for model in ("all","cycle"):
        v=evaluate(t,y,e,a.f,a.g,None,step,model)
        for k in ["condition","second","second_cos","second_sin","second_reg","second_half",
                  "second_two","second_cycle","primary","primary_half","primary_two","primary_cycle"]:
            out[model+"_"+k]=v[k]
        out[model+"_rival"]=max(v["relative"+f"{k:+d}"] for k in (-2,-1,1,2))
        estimates.append(v)
    assert np.isclose(out["all_second"],a.second,rtol=1.e-6,atol=1.e-9)
    errors={"original":a.second_err}
    for name in ["all","cycle"]:
        for key in ["reg","half","two","cycle"]:
            errors[name+"_"+key]=out[name+"_second_"+key]
    errors["model_shift"]=np.hypot(*(estimates[0]["second_"+k]-estimates[1]["second_"+k]
                                     for k in ("cos","sin")))
    out.update(model_shift=errors["model_shift"],limiting=max(errors,key=errors.get),
               conservative=max(errors.values()))
    if not np.all(np.isfinite(list(errors.values()))) or max(v["condition"] for v in estimates)>1.e4:
        return dict(out,status="unstable")
    out["min_score"]=min(v["second"] for v in estimates)/out["conservative"]
    out["survives"]=(out["min_score"]>=4 and max(out[m+"_rival"] for m in ["all","cycle"])<1)
    return out


def run():
    long=read("stars_late")
    rows=pd.DataFrame([sensitivity(a) for a in long.itertuples()])
    save(rows,"repeat_errors")
    ledger=read("ledger").query("interior").copy()
    tab=ledger[["id","type","I","V","p","e","p2","e2","amp","amp2","I_freq","I_passes","late",
                "late_n","late_status","late_primary_score","late_second","late_second_err","late_screen",
                "cut_mmag","usable","long_single","positive","frozen","unflagged","no_prior","outcome"]].copy()
    for name in ["early","late"]:
        v=read("stars_"+name)[["id","flux","g"]].copy()
        v[name+"_AB"]=31.4-2.5*np.log10(v.flux)
        tab=tab.merge(v.rename(columns={"flux":name+"_nJy","g":name+"_frequency"}),
                      on="id",how="left",validate="one_to_one")
    tab["published_main_h"]=24*tab.p
    tab["tested_second_h"]=24/tab.late_frequency.fillna(tab.early_frequency)
    tab=tab.merge(rows[["id","status","conservative","min_score","survives","retained","limiting"]],
                  on="id",how="left",validate="one_to_one")
    pos=read("positions")[["id","late_clear","late_original","repeat","lost_repeat"]]
    tab=tab.merge(pos,on="id",validate="one_to_one")
    tab["clear_original"]=tab.late_clear.eq(True)&tab.late_original.eq(True)
    ok=tab.usable&tab.status.eq("fit")
    tab["cut_mmag"]=tab.cut_mmag.where(ok)
    tab["adjusted_mmag"]=4000*tab.conservative.where(ok)
    # Peak minus trough in units of twice the flux at the midpoint magnitude.
    tab["fractional_percent"]=100*np.sinh(.4*np.log(10)*tab.adjusted_mmag/1000)
    assert len(tab)==tab.id.nunique()==276
    assert (tab.loc[ok,"adjusted_mmag"]>=tab.loc[ok,"cut_mmag"]-1.e-7).all()
    save(tab,"parameters")
    out=[]
    for group in ["positive","long_single","frozen","unflagged","no_prior"]:
        for clear in [False,True]:
            z=tab[tab[group]]
            r=z[z.adjusted_mmag.notna()]
            if clear:
                r=r[r.clear_original]
            out.append(dict(sample=group,clear_required=clear,parent=len(z),sensitive=len(r),
                original=r.cut_mmag.median(),p16=r.adjusted_mmag.quantile(.16),
                median=r.adjusted_mmag.median(),p84=r.adjusted_mmag.quantile(.84),
                below20=(r.adjusted_mmag<=20).sum(),below30=(r.adjusted_mmag<=30).sum(),
                below40=(r.adjusted_mmag<=40).sum(),both_models=r.survives.eq(True).sum()))
    d=pd.DataFrame(out)
    save(d,"sensitivity")
    print(d.round(2).to_string(index=False))
    print(tab[tab.positive|tab.late_screen.eq(True)][["id","adjusted_mmag","min_score","survives",
          "retained","limiting","clear_original"]].round(4).to_string(index=False))


if __name__=="__main__":
    run()
