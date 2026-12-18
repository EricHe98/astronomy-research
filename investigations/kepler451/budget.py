"""Season-level checks, centroid alternative and a physical scale for the contrast."""
import json
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from preflight import HERE,STAR,PER,save,table
from wise_test import design,fit,I

ZERO={"w1":(309.540,4.582,3.3526),"w2":(171.787,2.516,4.6028)}


def read(band,kind):
    return pd.read_csv(HERE/(band+"_"+kind+".csv"),dtype={"source":str})


def data(band,survey="neo"):
    z=read(band,"target")
    z=z[(z.survey==survey)&z.usable&z.outside].copy()
    z=z[z.groupby("season").mjd.transform("size")>=2].copy()
    z["x"]=design(z.phase.values,"cosine")[:,0]
    z["y"]=z.flux/z.groupby("season").flux.transform("mean")-1
    z["dx"]=z.x-z.groupby("season").x.transform("mean")
    return z


def projected(z):
    # Positive points toward the neighbour, using epoch-2016 directions.
    a=table("gaia")[0].iloc[:2]
    vec=(a.iloc[1][["RA_ICRS","DE_ICRS"]].astype(float).values-
         a.iloc[0][["RA_ICRS","DE_ICRS"]].astype(float).values)
    vec*=3600*np.array([np.cos(np.deg2rad(46.066407)),1.])
    sep=np.linalg.norm(vec)
    v=vec/sep
    z=z.copy()
    z["along"]=v[0]*z.east+v[1]*z.north
    z["across"]=-v[1]*z.east+v[0]*z.north
    out={"sep_2016":float(sep)}
    for name in ("along","across"):
        dz=z[name]-z.groupby("season")[name].transform("mean")
        frame=pd.DataFrame({"xx":z.dx**2,"xy":dz*z.dx,"season":z.season})
        xx,xy=frame.groupby("season")[["xx","xy"]].sum().values.T
        w=np.random.default_rng(5).multinomial(len(xx),np.ones(len(xx))/len(xx),size=8000)
        lo,hi=np.quantile((w@xy)/(w@xx),[.025,.975])
        out[name]=[xy.sum()/xx.sum(),lo,hi]
    # Centroid residualization in wise_test is intentionally conservative.
    # Here estimate the joint least squares solution removing predictors from both axes.
    for key in ("east","north","chi"):
        x=z[key]-z.groupby("season")[key].transform("mean")
        out["joint_"+key]=np.linalg.lstsq(np.column_stack([z.dx,x]),z.y,rcond=None)[0][0]
    return out


def contrasts(z,band):
    z=z.copy()
    zp,dzp,wave=ZERO[band]
    scale=1000*zp*10**(-.4*13)
    dg=z.groupby("season")
    # A separate multiplicative scale per season. Equal statistical weight per frame.
    def score(a):
        v=1+a*z.x
        c=(z.flux*v).groupby(z.season).transform("sum")/(v*v).groupby(z.season).transform("sum")
        return np.sum((z.flux-v*c)**2)
    exact=minimize_scalar(score,bounds=(-.5,.5),method="bounded").x
    y=z.flux-dg.flux.transform("mean")
    r=pd.DataFrame(dict(xx=z.dx**2,xy=z.dx*y*scale,season=z.season))
    xx,xy=r.groupby("season")[["xx","xy"]].sum().values.T
    rng=np.random.default_rng(284)
    weights=rng.multinomial(len(xx),np.ones(len(xx))/len(xx),size=8000)
    delta=xy.sum()/xx.sum()
    d=(weights@xy)/(weights@xx)*rng.normal(1,dzp/zp,len(weights))
    return dict(exact=exact,mean_mjy=float((z.flux*scale).mean()),delta_mjy=delta,
                flux_ci=np.quantile(d,[.025,.975]).tolist())


def alias_test(z,band):
    # These are cadence/clock alternatives, not a search for a new clock.
    out=[]
    for label,freq in [("fixed",1/PER),("half",.5/PER),("twice",2/PER),
                       ("minus_day",1/PER-1),("plus_day",1/PER+1),
                       ("Gaia",3.9756702991987853),("twice_Gaia",2*3.9756702991987853)]:
        x=pd.DataFrame(design((z.bjd.to_numpy()-2455276.60843)*freq,"free"),index=z.index)
        x=(x-x.groupby(z.season).transform("mean")).to_numpy()
        beta=np.linalg.lstsq(x,z.y.to_numpy(),rcond=None)[0]
        residual=z.y-x@beta
        out.append(dict(band=band,alternative=label,freq=freq,free_amp=np.linalg.norm(beta),
                        rms=np.sqrt(np.mean(residual**2)),without=np.sqrt(np.mean(z.y**2))))
    return out


def budget(b):
    z=data(b)
    q=read(b,"tests")
    t=q[(q.source==STAR)&(q.survey=="neo")].set_index("variant")
    main=t.loc["all"]
    amp=main.amplitude
    control=json.loads((HERE/(b+"_control.json")).read_text())["p95_control_abs"]
    controls=q[(q.source!=STAR)&(q.survey=="neo")&(q.epochs>=10)]
    sys=projected(z)
    physical=contrasts(z,b)
    # Resample whole year-pairs while preserving the original season offsets.
    grp=pd.DataFrame(dict(xx=z.dx**2,xy=z.dx*z.y,group=(z.season-1)//2))
    xx,xy=grp.groupby("group")[["xx","xy"]].sum().values.T
    w=np.random.default_rng(42).multinomial(len(xx),np.ones(len(xx))/len(xx),size=8000)
    year=np.quantile((w@xy)/(w@xx),[.025,.975])
    u=read(b,"target")
    u=u[(u.survey=="neo")&u.usable].copy()
    u["phase"]=(u.phase-np.where(u.mjd<57196.47882488,1.57,.57)/86400/PER)%1
    corrected=fit(u[np.minimum(u.phase%.5,.5-u.phase%.5)>.055],reps=0)
    # Robust empirical envelope, not a confidence interval with known coverage.
    # Add control floor and model excursions to the larger resampling half-width.
    loo=t[t.index.str.startswith("omit_")].amplitude
    trial=t.loc[["all","strict","allow_degraded","free","double","lambert","shift-0.005",
                 "shift0.005","adjust_east","adjust_north","adjust_chi"]].amplitude.tolist()
    trial+=[physical["exact"],corrected["amplitude"]]+[v for k,v in sys.items() if k.startswith("joint_")]
    width=max(abs(np.array([main.lo,main.hi,*year,loo.min(),loo.max()])-amp))
    method=max(abs(np.array(trial)-amp))
    span=width+control+method
    delta=physical["delta_mjy"]
    # Retain the absolute bootstrap and calibration error plus the two empirical terms.
    de=max(abs(np.array(physical["flux_ci"])-delta))+delta*(control+method)/amp
    return dict(amplitude=amp,year_ci=year.tolist(),loo=[loo.min(),loo.max()],
                control_p95=control,worst_control=float(controls.amplitude.abs().max()),
                corrected_clock=corrected,centroid=sys,flux=physical,resample_width=width,
                method_width=method,working_range=[amp-span,amp+span],
                mjy_working_range=[delta-de,delta+de],
                at_12pct_blend=1.12*amp,blend_only_shift_arcsec=sys["sep_2016"]*amp/1.12,
                diluted_target_shift_arcsec=-sys["sep_2016"]*amp*.12/1.12,
                mag_difference=2.5*np.log10((1+amp/2)/(1-amp/2)))


def main():
    checks={}
    alternatives=[]
    seasons=[]
    for b in ZERO:
        checks[b]=budget(b)
        alternatives+=alias_test(data(b),b)
        for survey in ["neo","old"]:
            v=read(b,"target")
            for k,g in v[v.survey==survey].groupby("season"):
                m=g[g.usable&g.outside]
                h=fit(m,reps=0)
                seasons.append(dict(band=b,survey=survey,season=k,scan=g.scan.mean(),mjd=g.mjd.min(),
                    records=len(g),quality=g.usable.sum(),outside=g.outside.sum(),selected=len(m),
                    n=h["n"],amplitude=h["amplitude"],
                    information=(m.phase.apply(lambda p:-.5*np.cos(2*np.pi*p))).var(ddof=0)*len(m)))
    save(pd.DataFrame(seasons),"seasons")
    save(pd.DataFrame(alternatives),"aliases")
    (HERE/"budget.json").write_text(json.dumps(checks,indent=2)+"\n")
    for b,d in checks.items():
        print(b,d)


if __name__=="__main__":
    main()
