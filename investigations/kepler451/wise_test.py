"""Staged infrared fits with a fixed external clock and seasonal offsets."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.table import Table
from astropy.time import Time
from preflight import CACHE,HERE,STAR,save,phase,PER,ac
from wise_fetch import DIR
from roman_frames import stars

I=np.deg2rad(70.1)


def records(source,kind,band):
    file=DIR/f"{source}-{kind}.txt"
    if kind=="neo":
        t=Table.read(file,format="ascii.ipac").to_pandas()
    else:
        t=pd.read_csv(file,dtype={"cc_flags":str,"moon_masked":str})
        t.columns=[k.removesuffix("_ep") for k in t.columns]
    j=int(band[-1])-1
    if t.empty:
        return None
    t=t.sort_values("mjd").reset_index(drop=True)
    time=Time(t.mjd.to_numpy(),format="mjd",scale="utc")
    bjd,ph=phase(time)
    # Opposite seasons correspond to the two solar elongation branches of the scan.
    # Project Earth's barycentric position on the ecliptic east tangent at the star.
    d=ac.get_body_barycentric("earth",time).xyz.value
    n=ac.SkyCoord(294.635918,46.066407,unit="deg").cartesian.xyz.value
    e=np.cross([0,-np.sin(.409093),np.cos(.409093)],n)
    cat=pd.read_csv(HERE/"comparisons.csv",dtype={"Source":str}).set_index("Source").loc[source]
    dt=time.jyear-2016
    dx=(t.ra-cat.RA_ICRS)*3600*np.cos(np.deg2rad(cat.DE_ICRS))-.001*dt*cat.pmRA
    dy=(t.dec-cat.DE_ICRS)*3600-.001*dt*cat.pmDE
    z=pd.DataFrame(dict(source=source,survey=kind,band=band,mjd=t.mjd,bjd=bjd,phase=ph,
        season=1+(t.mjd.diff()>30).cumsum(),scan=np.sign(e@d).astype(int),
        obs=(t.scan_id.astype(str)+"_"+t.frame_num.astype(str)) if kind=="neo" else t.frame_id,
        east=dx,north=dy,dist=np.hypot(dx,dy),mag=t[band+"mpro"],err=t[band+"sigmpro"],
        chi=t[band+"rchi2"],qual=t.qi_fact,nb=t.nb,cc=t.cc_flags.str[j],moon=t.moon_masked.str[j]))
    z["flux"]=10**(-.4*(z.mag-13))
    z["clean"]=z.err.gt(0)&np.isfinite(z.mag)&z.cc.eq("0")&z.moon.eq("0")&(z.dist<=1.5)
    if kind=="neo":
        z["clean"]&=(t[band+"sat"].eq(0)&t.ph_qual.str[j].isin(["A","B"])&t[band+"frtr"].str.startswith("00"))
    # One match per exposure, chosen before using quality or brightness.
    z["nearest"]=z.groupby("obs").dist.rank(method="first")==1
    z["clean"]&=z.nearest
    z["usable"]=z.clean&(z.qual==1)
    z["tight"]=z.usable&(z.dist<.65)&(z.chi<3)&(z.nb==1)
    z["outside"]=np.minimum(ph%.5,.5-ph%.5)>.055
    assert not z[z.clean].obs.duplicated().any()
    return z


def design(p,model):
    angle=2*np.pi*p
    cols=[-.5*np.cos(angle)]
    if model=="lambert":
        alpha=np.arccos(-np.sin(I)*np.cos(angle))
        v=(np.sin(alpha)+(np.pi-alpha)*np.cos(alpha))/np.pi
        cols=[v/np.sin(I)]
    if model in ("free","double"):
        cols.append(-.5*np.sin(angle))
    if model=="double":
        cols.extend([.5*np.cos(2*angle),.5*np.sin(2*angle)])
    return np.column_stack(cols)


def fit(d,model="cosine",seed=2671,reps=4000):
    # A season with a single retained exposure has no within-season information.
    pieces=[]
    for _,g in d.groupby("season"):
        if len(g)<2:
            continue
        x=design(g.phase.to_numpy(),model)
        y=g.flux.to_numpy()
        y=y/y.mean()-1
        x=x-x.mean(axis=0)
        pieces.append((x.T@x,x.T@y,len(y)))
    if not pieces:
        return dict(n=0,epochs=0,amplitude=np.nan)
    xx=np.stack([c[0] for c in pieces])
    xy=np.stack([c[1] for c in pieces])
    beta=np.linalg.lstsq(xx.sum(0),xy.sum(0),rcond=None)[0]
    a=dict(n=sum(c[2] for c in pieces),epochs=len(pieces),amplitude=beta[0])
    if model in ("free","double"):
        a.update(sin=beta[1],lag=np.arctan2(beta[1],beta[0])/(2*np.pi))
    if model=="double":
        a.update(harmonic_cos=beta[2],harmonic_sin=beta[3])
    if reps and len(pieces)>=4:
        rng=np.random.default_rng(seed)
        counts=rng.multinomial(len(pieces),np.ones(len(pieces))/len(pieces),size=reps)
        sx=np.einsum("ab,bcd->acd",counts,xx)
        sy=counts@xy
        sample=np.einsum("ijk,ik->ij",np.linalg.pinv(sx),sy)
        a["lo"],a["hi"]=np.quantile(sample[:,0],[.025,.975])
        a["se"]=sample[:,0].std(ddof=1)
        if model in ("free","double"):
            lag=np.arctan2(sample[:,1],sample[:,0])/(2*np.pi)
            a["lag_lo"],a["lag_hi"]=np.quantile(lag,[.025,.975])
    return a


def randomize(d):
    # Same visit cadence and fluxes. Independently rotate each season's phase origin.
    rng=np.random.default_rng(3329)
    n=20000
    top=np.zeros(n)
    bottom=np.zeros(n)
    for _,g in d.groupby("season"):
        if len(g)<2:
            continue
        base=design(g.phase.to_numpy(),"free")
        base-=base.mean(axis=0)
        y=g.flux.to_numpy()
        y=y/y.mean()-1
        a=rng.uniform(0,2*np.pi,n)
        v=np.column_stack([np.cos(a),np.sin(a)])
        top+=v@(base.T@y)
        bottom+=np.einsum("ij,jk,ik->i",v,base.T@base,v)
    sim=top/bottom
    observed=fit(d,reps=0)["amplitude"]
    return dict(n=n,as_large=int(sum(sim>=observed)),p95=float(np.quantile(abs(sim),.95)))


def tests(z):
    tag=dict(source=z.source.iloc[0],survey=z.survey.iloc[0],band=z.band.iloc[0])
    m=z[z.usable&z.outside]
    for name,t in [("all",m),("strict",z[z.tight&z.outside]),
                   ("allow_degraded",z[z.clean&z.outside&(z.qual>0)]),
                   ("scan_plus",m[m.scan==1]),("scan_minus",m[m.scan==-1]),
                   ("first",m[m.season<=10]),("last",m[m.season>10])]:
        yield dict(**tag,variant=name,**fit(t))
    for model in ("free","double","lambert"):
        yield dict(**tag,variant=model,**fit(m,model))
    for shift in [-.005,.005]:
        q=z[z.usable].copy()
        q["phase"]=(q.phase+shift)%1
        yield dict(**tag,variant="shift"+str(shift),**fit(q[np.minimum(q.phase%.5,.5-q.phase%.5)>.055]))
    for col in ("east","north","chi"):
        q=m.dropna(subset=[col]).copy()
        # Remove a linear dependence on the within-season centroid or PSF residual.
        dm=q.flux/q.groupby("season").flux.transform("mean")-1
        x=q[col]-q.groupby("season")[col].transform("mean")
        q["flux"]=1+dm-x*(dm@x)/max(x@x,1.e-12)
        yield dict(**tag,variant="adjust_"+col,**fit(q))
    for season in sorted(m.season.unique()):
        yield dict(**tag,variant="omit_"+str(season),**fit(m[m.season!=season],reps=0))


def run(band):
    import json
    ctrl,target=stars("F213")
    rows,metrics,counts=[],[],[]
    for source in [STAR,*ctrl.Source]:
        for cat in ("neo","old"):
            z=records(source,cat,band)
            if z is None:
                assert source!=STAR
                metrics.append(dict(source=source,band=band,survey=cat,variant="all",**fit(pd.DataFrame(columns=["season"]))))
                counts.append(dict(source=source,survey=cat,total=0,within=0,duplicates=0,clean=0,usable=0,outside=0))
                continue
            main=z[z.usable&z.outside]
            if source==STAR:
                rows.append(z)
                metrics.extend(tests(z))
                if cat=="neo":
                    null=randomize(main)
            else:
                metrics.append(dict(source=source,band=band,survey=cat,variant="all",**fit(main)))
            counts.append(dict(source=source,survey=cat,total=len(z),within=int((z.dist<=1.5).sum()),
                        duplicates=int((~z.nearest).sum()),clean=z.clean.sum(),usable=z.usable.sum(),outside=len(main)))
    save(pd.concat(rows),band+"_target")
    save(pd.DataFrame(counts),band+"_counts")
    t=pd.DataFrame(metrics)
    save(t,band+"_tests")
    v=t[(t.survey=="neo")&(t.source!=STAR)&(t.epochs>=10)]
    out=dict(controls=len(v),p95_control_abs=v.amplitude.abs().quantile(.95),
             median_control=v.amplitude.median(),randomized=null)
    (HERE/(band+"_control.json")).write_text(json.dumps(out,indent=2)+"\n")
    print(out)
    print(t[(t.source==STAR)&(t.survey=="neo")][["variant","n","epochs","amplitude","lo","hi","lag"]].head(15).round(4).to_string(index=False))


if __name__=="__main__":
    run(sys.argv[1] if len(sys.argv)>1 else "w1")
