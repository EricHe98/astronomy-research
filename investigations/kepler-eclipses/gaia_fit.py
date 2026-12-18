"""Phase-locked DR4 colour statistic on paired field-of-view transits."""
import numpy as np
import pandas as pd
from astropy.time import Time
from basics import C,HERE,read,save,basis,measures,centered,QUAD
from fitting import timing

LB=1.550519768e-8


def clock(a):
    if np.isfinite(a.frequency):
        f=a.frequency*(1+LB)
        if abs(f-1/a.per)*2000<.3:
            return f,"DR4"
    if a.gate=="pass":
        return 1/a.p,"ZTF"
    return np.nan,"no_clock"


def sources():
    x=read("gaia_inventory")
    p=read("priors")[["KIC","epoch","per","pdepth","sdepth","A"]]
    t=read("clocks")[["KIC","gate","p"]]
    d=read("pairs")[["KIC","included","gaia_clean"]]
    return x.merge(p,on="KIC").merge(t,on="KIC").merge(d,on="KIC").sort_values("KIC")


def coeff(p,y,n):
    B=np.column_stack([np.ones(len(p)),basis(p,n)])
    return np.linalg.lstsq(B,y,rcond=None)[0],np.linalg.cond(B)


def pair(p,flux,n=4):
    # Rows are common FoV transits. Each column has its own CCD time.
    if np.ndim(p)==1:
        p=np.column_stack([p,p])
    fits=[coeff(phase,y,n) for phase,y in zip(p.T,flux.T)]
    cond=max(c for b,c in fits)
    a,c=[measures(b[0]+basis(QUAD,n)@b[1:]) for b,_ in fits]
    return dict(bp=a["A"],rp=c["A"],contrast=a["A"]-c["A"],b1=a["d1"],b2=a["d2"],r1=c["d1"],
                r2=c["d2"],cond=cond)


def ok(estimate):
    e=estimate
    return e["cond"]<=6 and e["b1"]+e["b2"]>.15 and e["r1"]+e["r2"]>.15


def blocks(d):
    return (d.t.diff().fillna(0)>4).cumsum().to_numpy()


def score(d,a):
    f,origin=clock(a)
    result=dict(KIC=a.KIC,group=a.group,included=a.included,n=len(d),timing=origin,frequency=f)
    if not np.isfinite(f) or len(d)<16:
        result["gate"]="clock" if not np.isfinite(f) else "count"
        return result,[]
    t=d.t.to_numpy()
    epoch=a.epoch+2400000.
    ref=np.median(t)
    origin_time=ref-centered((ref-epoch)/a.per)/f
    phase=((t-origin_time)*f)%1
    gp=((d.g_tdb.to_numpy()-origin_time)*f)%1
    colour=((d[["bp_tdb","rp_tdb"]].to_numpy()-origin_time)*f)%1
    g=d.g_flux.to_numpy()
    b,cond=coeff(gp,g,4)
    offset,gap=timing(gp,b[1:])
    p=(phase-offset)%1
    result.update(offset=offset,gap=gap,anchor=origin_time+offset/f)
    group=blocks(d)
    y=d[["bp_flux","rp_flux"]].to_numpy()
    result["blocks"]=len(np.unique(group))
    enough=True
    for q,name in zip(QUAD,["one","two","up","down"]):
        j=abs(centered(p-q))<=.07
        result[name]=int(sum(j))
        result[name+"_clusters"]=len(np.unique(group[j]))
        enough&=result[name]>=3 and result[name+"_clusters"]>=2
    result["midpoint"]=pair(p,y)["contrast"]
    p=colour-offset
    main=pair(p,y)
    result.update(main)
    reasons=[]
    if len(d)<40:
        reasons.append("count")
    if result["blocks"]<10:
        reasons.append("blocks")
    if not enough:
        reasons.append("phase")
    if main["cond"]>6:
        reasons.append("rank")
    if main["b1"]+main["b2"]<=.15 or main["r1"]+main["r2"]<=.15:
        reasons.append("depth")
    result["gate"]=";".join(reasons) or "pass"
    result["clock_risk"]=abs(offset)>.09 or abs(gap)>.06
    for key,n,shift in [("three",3,0),("five",5,0),("plus",4,.01),("minus",4,-.01)]:
        alt=pair(p+shift,y,n)
        result[key]=alt["contrast"] if ok(alt) else np.nan
    leave=[]
    if result["gate"]=="pass":
        for h in np.unique(group):
            k=group!=h
            gb,_=coeff(gp[k],g[k],4)
            change=timing(gp[k],gb[1:])[0]
            m=pair(colour[k]-change,y[k])
            leave.append(dict(KIC=a.KIC,block=h,date=t[~k].mean(),dropped=int(sum(~k)),offset=change,**m))
        loo=pd.DataFrame(leave)
        result["jk"]=np.std(loo.contrast.to_numpy())*np.sqrt(len(loo)-1)
        result["worst_cond"]=loo.cond.max()
    return result,leave
