"""Whole-system bootstrap with synchronized season weights and jackknife influence curves."""
import json
import numpy as np
import pandas as pd
from paired import series
from basics import C,HERE,read,save,mad
from optical import arrays
from fitting import fit
from physics import temperature

DRAWS=12000
SEED=20261218


def blocks(k,band):
    z=series(k,band)
    result=[]
    for s,g in z.groupby("season"):
        keep=z[z.season!=s]
        a=fit(*arrays(keep)[:4])[0]
        # The same optical year or the same WISE half-year is shared by every star.
        # WISE labels are rounded from the mean date of the entire season.
        stamp=int(s) if band=="r" else int(np.rint((g.mjd.mean()-56600)/182.625))
        result.append(dict(KIC=k,band=band,season=s,stamp=stamp,n=len(g),date=g.mjd.mean(),
                           without=a["A"],cond=a["cond"]))
    return result


def perturb(tab,idx,rng):
    # Studentizing the delete-one series gives a linearized block bootstrap.
    # Resample a common set of mission seasons to keep correlations across stars.
    tags=np.unique(tab.stamp)
    influence=np.zeros((len(tags),len(idx)))
    for j,k in enumerate(idx):
        b=tab[tab.KIC==k]
        n=len(b)
        value=-(b.without.to_numpy()-b.without.mean())*np.sqrt((n-1)/n)
        np.add.at(influence[:,j],np.searchsorted(tags,b.stamp),value)
    count=rng.multinomial(len(tags),np.ones(len(tags))/len(tags),size=DRAWS)
    return (count-1)@influence


def summary(y):
    lo,med,hi=np.nanpercentile(y,[2.5,50,97.5])
    return dict(low=lo,med=med,high=hi)


def main():
    a=read("pairs").query("included").set_index("KIC")
    p=read("physical").set_index("KIC").loc[a.index]
    c=read("challenges").set_index("test")
    rng=np.random.default_rng(SEED)
    tab=pd.DataFrame([v for b in ["r","w1"] for k in a.index for v in blocks(k,b)])
    save(tab,"block_influence")
    r=perturb(tab[tab.band=="r"],a.index,rng)
    w=perturb(tab[tab.band=="w1"],a.index,rng)
    delta=a.change.to_numpy()
    reference=a.group=="similar"
    # Treat the full dispersion of the control changes, including true colour, as a floor.
    scatter=mad(delta[reference])
    cadence=np.quantile(abs(a.cadence_error),.90)
    base=max(scatter,cadence)
    variants=["a4","a8","abin","minus","plus","thinned"]
    alternatives=read("case_tests").set_index("KIC").loc[a.index]
    model=alternatives[variants].sub(a.change,axis=0).abs().max(axis=1).to_numpy()
    random=np.std(r-w,axis=0)
    scale=np.maximum(random,base)
    # Keep changes with real scatter and test-dependent bias visible in the object table.
    details=pd.DataFrame(dict(KIC=a.index,group=a.group.to_numpy(),change=delta,year_sd=r.std(axis=0),season_sd=w.std(axis=0),
         statistical=random,control_floor=scatter,cadence_floor=cadence,model_shift=model,
         low=delta-1.96*scale-model,high=delta+1.96*scale+model))
    # Post-test expansion for real scan/quality disagreements. Preserve the original range.
    extra_methods=["tight","relaxed","concurrent","early","late","forward","reverse"]
    full=alternatives[variants+extra_methods].sub(a.change,axis=0).abs().max(axis=1).to_numpy()
    details["expanded_shift"]=full
    details["expanded_low"]=delta-1.96*scale-full
    details["expanded_high"]=delta+1.96*scale+full
    save(details,"uncertainties")
    print(details.query("group=='unequal'")[["KIC","expanded_low","expanded_high"]].round(4).to_string(index=False))
    print("plot extrema",details.expanded_low.min(),details.expanded_high.max())
    extra=np.sqrt(np.maximum(0,base**2-random**2))*rng.standard_normal(r.shape)
    sims=delta+r-w+extra
    all_draws={}
    temp=[]
    for j,k in enumerate(a.index):
        t=p.at[k,"Teff"]
        # Interpolate only inside the same monotone two-band colour model as the report.
        from physics import log_ratio
        q=np.linspace(.35,2,16001)
        model_colour=log_ratio(t,q,.62)-log_ratio(t,q,3.35)
        color=2*(np.arctanh(np.clip(a.at[k,"r_A"]+r[:,j],-.95,.95))-
                 np.arctanh(np.clip(a.at[k,"w1_A"]+w[:,j]-extra[:,j],-.95,.95)))
        ratios=np.interp(color,model_colour[::-1],q[::-1],left=np.nan,right=np.nan)
        temp.append(t*(1-ratios))
    temp=np.column_stack(temp)
    for group in ("unequal","similar","intermediate"):
        ids=np.flatnonzero(a.group==group)
        selection=rng.choice(ids,(DRAWS,len(ids)))
        rows=np.arange(DRAWS)[:,None]
        all_draws[group]=np.median(sims[rows,selection],axis=1)
        all_draws[group+"_K"]=np.nanmedian(temp[rows,selection],axis=1)
        all_draws[group+"_stars"]=np.median(delta[selection],axis=1)
        all_draws[group+"_time"]=np.median((delta+r-w)[:,ids],axis=1)
    for suffix in ("","_stars","_time"):
        all_draws["difference"+suffix]=all_draws["unequal"+suffix]-all_draws["similar"+suffix]
    out=dict(seed=SEED,draws=DRAWS,control_mad=scatter,cadence_p90=cadence,
             resampled={key:summary(val) for key,val in all_draws.items()})
    envelope={}
    for label,col in (("unequal","unequal_median"),("difference","difference")):
        central=c.loc["main",col]
        nuisance=c.loc[variants+["relaxed","tight","clean","early","late","forward","reverse","concurrent","matched_depth"],col]
        spread=max(abs(nuisance-central).max(),abs(c.loc["cadence_bias",col]))
        stat=out["resampled"][label]
        envelope[label]=dict(central=central,shift=spread,low=stat["low"]-spread,high=stat["high"]+spread)
    out["envelope"]=envelope
    leave=[]
    for k in a.index:
        d=a.drop(index=k).groupby("group").change.median()
        leave.append(dict(excluded=k,unequal=d.unequal,difference=d.unequal-d.similar))
    save(pd.DataFrame(leave),"leave_one_out")
    with (HERE/"budget.json").open("w") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")
    np.savez_compressed(C/"draws.npz",**all_draws)
    print("control",scatter,"cadence",cadence)
    print(json.dumps(envelope,indent=1))
    print(out["resampled"]["unequal_K"])


if __name__=="__main__":
    main()
