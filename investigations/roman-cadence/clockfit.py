"""Fit a pre-specified pair on a short visit. All daily alternatives use the same data and weights."""
import numpy as np
from modes import SID,mad,solve

RIVALS=[-2,-1,1,2]
FLOOR=.004


def pair(t,f):
    q=2*np.pi*t*f
    return np.column_stack([np.cos(q),np.sin(q)])


def design(t,f,g):
    return np.column_stack([np.ones(len(t)),(t-t.mean())/np.ptp(t),
                            pair(t,f),pair(t,2*f),pair(t,3*f),pair(t,g)])


def fit(t,y,e,f,g):
    x=design(t,f,g)
    # Huber reweighting. Limit the leverage of optimistic point errors as well.
    scale=np.median(e)
    base=np.clip((scale/e)**2,.25,4.)
    w=base
    for _ in range(4):
        b=solve(x,y,w)
        r=y-x@b
        cut=2.5*max(mad(r),scale)
        w=base*cut/np.maximum(abs(r),cut)
    b=solve(x,y,w)
    return x,b,w,y-x@b


def leave(t,x,y,w,hours):
    """Vector delete-block uncertainty and weakest projected recovery on omission."""
    bins=np.floor(24*t/hours).astype(int)
    start=np.r_[0,np.flatnonzero(np.diff(bins))+1]
    if len(start)<3:
        return None
    gram=np.add.reduceat(x[:,:,None]*(w[:,None]*x)[:,None,:],start,axis=0)
    rhs=np.add.reduceat((w*y)[:,None]*x,start,axis=0)
    m=gram.sum(axis=0)-gram
    if np.max(np.linalg.cond(m))>1.e10:
        return None
    beta=np.linalg.solve(m,(rhs.sum(axis=0)-rhs)[:,:,None])[:,:,0]
    v=beta-beta.mean(axis=0)
    se=np.sqrt((len(start)-1)/len(start)*(v*v).sum(axis=0))
    return beta,se


def assess(t,y,e,f,g):
    good=np.isfinite(y+e)&(e>0)
    t,y,e=t[good],y[good],e[good]
    n=len(t)
    hours=np.ptp(t)*24 if n else 0.
    out=dict(n=n,hours=hours,status="sparse")
    if not np.isfinite(f+g):
        return dict(out,status="no_frequency")
    if n<45 or hours<1:
        return out
    x,b,w,r=fit(t,y,e,f,g)
    out["condition"]=np.linalg.cond(x*np.sqrt(w)[:,None])
    if out["condition"]>1.e4:
        return dict(out,status="ill_conditioned")
    rss=np.dot(w,r*r)
    cov=np.linalg.inv(x.T@(w[:,None]*x))*rss/(n-len(b))
    out.update(scatter=mad(r),rms=np.std(r),point_error=np.median(e),
               down=int(sum(abs(r)>2.5*max(mad(r),np.median(e)))))
    for label,sl in [("primary",slice(2,4)),("second",slice(-2,None))]:
        vec=b[sl]
        u=vec/max(np.linalg.norm(vec),1.e-15)
        out.update({label:np.linalg.norm(vec),label+"_cos":vec[0],label+"_sin":vec[1],
                    label+"_reg":np.sqrt(u@cov[sl,sl]@u)})
    for label,h in [("half",.5),("two",2)]:
        z=leave(t,x,y,w,h)
        if z is None:
            return dict(out,status="few_blocks")
        beta,se=z
        out["bins_"+label]=len(beta)
        out["primary_"+label]=np.linalg.norm(se[2:4])
        out["second_"+label]=np.linalg.norm(se[-2:])
        out["min_"+label]=np.min(beta[:,-2:]@u)
    h=x[:,:-2]
    r0=y-h@solve(h,y,w)
    base=w@(r0*r0)
    out["gain"]=base-rss
    for k in RIVALS:
        xj=np.column_stack([h,pair(t,g+k*SID)])
        rr=y-xj@solve(xj,y,w)
        out[f"gain{k:+d}"]=base-w@(rr*rr)
    out["max_daily"]=max(out[f"gain{k:+d}"] for k in RIVALS)/max(out["gain"],1e-18)
    out["status"]="fit"
    return out


def empirical(ref):
    """Use the actual spread of local controls, including variable interlopers."""
    d=dict(comparisons=len(ref))
    for label in ["primary","second"]:
        d[label+"_noise"]=np.nan
        if len(ref)>=20:
            v=ref[[label+"_cos",label+"_sin"]].values
            centre=np.median(v,axis=0)
            rms=np.sqrt(np.mean(np.sum(v*v,axis=1))/2)
            width=np.quantile(np.linalg.norm(v-centre,axis=1),.68)/np.sqrt(-2*np.log(.32))
            d[label+"_noise"]=max(rms,width,np.linalg.norm(centre))
    return d


def score(row,noise):
    if row["status"]!="fit" or noise["comparisons"]<20:
        row.update(screen=False)
        return
    for key in ["primary","second"]:
        err=max([FLOOR,noise[key+"_noise"]]+[row[key+"_"+s] for s in ["reg","half","two"]])
        row[key+"_err"]=err
        row[key+"_score"]=row[key]/err
    row["signal"]=row["second_score"]>=4
    row["beats_daily"]=row["max_daily"]<1
    row["coverage"]=row["n"]>=400 and row["hours"]>=16
    row["screen"]=row["signal"] and row["beats_daily"] and row["coverage"]
