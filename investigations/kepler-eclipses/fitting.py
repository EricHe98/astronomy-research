"""Remove block offsets jointly with a periodic shape. No eclipse sorting or IR clock search."""
import numpy as np
from scipy.optimize import minimize_scalar
from basics import basis,centered,measures,mad,QUAD


def fit(phase,flux,err,blocks,n=6,robust=3):
    x=basis(phase,n)
    y=np.asarray(flux)
    if len(y)<2*n+4 or not np.isfinite(y).all():
        raise ValueError("inadequate")
    _,idx=np.unique(blocks,return_inverse=True)
    g=np.eye(idx.max()+1)[idx]
    w0=np.clip(np.median(err)/np.asarray(err),.5,2)**2
    w=w0
    for it in range(robust+1):
        # Weighted projection of both X and y off the block means.
        avg=(g.T*w)/(g.T@w)[:,None]
        u=x-(avg@x)[idx]
        v=y-(avg@y)[idx]
        b=np.linalg.lstsq(u*np.sqrt(w[:,None]),v*np.sqrt(w),rcond=1.e-8)[0]
        residual=v-u@b
        if it<robust:
            scale=max(mad(residual),np.median(err),.003)
            w=w0*np.minimum(1.,(2.5*scale/np.maximum(abs(residual),1.e-9))**2)
    base=np.median(y-x@b)
    pred=basis(QUAD,n)@b+base
    pars=measures(pred)
    pars.update(cond=np.linalg.cond(u),noise=mad(residual))
    return pars,b,base,residual


def windows(phase,flux,err,blocks,width=.04):
    _,b,c,r=fit(phase,flux,err,blocks)
    corrected=basis(phase)@b+c+r
    v=[corrected[abs(centered(phase-q))<=width] for q in QUAD]
    return (measures(np.array([np.median(a) for a in v]))["A"] if min(map(len,v))>=3 else np.nan)


def timing(phase,b):
    n=len(b)//2
    p=np.linspace(-.12,.12,601)
    bottom=[p[np.argmin(basis(p+q,n)@b)] for q in [0.,.5]]
    return np.mean(bottom),bottom[1]-bottom[0]


def clock(t,f,e,blocks,epoch,period):
    ref=np.median(t)
    span=np.ptp(t)
    old=(t-epoch)/period
    u=(t-ref)/span
    def loss(drift):
        _,_,_,r=fit(old+drift*u,f,e,blocks,n=4,robust=0)
        return np.mean(np.minimum(abs(r),.10)**2)
    grid=np.arange(-.80,.801,.02)
    j=np.argmin([loss(d) for d in grid])
    shift=minimize_scalar(loss,bounds=(grid[j]-.02,grid[j]+.02),method="bounded",options={"xatol":1e-6}).x
    p=1/(1/period+shift/span)
    a=ref-centered((ref-epoch)/period)*p
    _,b,_,_=fit((t-a)/p,f,e,blocks)
    off,gap=timing((t-a)/p,b)
    anchor=a+off*p
    return dict(anchor=anchor,p=p,drift=shift,centering=off,gap=gap,span=span,reference=ref)


def details(phase,f,e,blk,season):
    pars,b,c,r=fit(phase,f,e,blk)
    pars.update(zip(("tshift","gap"),timing(phase,b)))
    pars["a4"]=fit(phase,f,e,blk,n=4)[0]["A"]
    pars["a8"]=fit(phase,f,e,blk,n=8)[0]["A"]
    pars["abin"]=windows(phase,f,e,blk)
    pars["rms"]=float(np.sqrt(np.mean(r**2)))
    pars["n"]=len(f)
    pars["seasons"]=len(np.unique(season))
    for tag,q in zip(("one","two","up","down"),QUAD):
        h=abs(centered(phase-q))<=.05
        pars[tag]=h.sum()
        pars[tag+"_s"]=len(np.unique(season[h]))
    return pars


def jackknife(phase,f,e,blk,season):
    v=[]
    for h in np.unique(season):
        k=season!=h
        a=fit(phase[k],f[k],e[k],blk[k])[0]
        v.append(a["A"])
    return np.std(v)*np.sqrt(len(v)-1)
