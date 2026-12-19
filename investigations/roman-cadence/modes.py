"""Fit time-variable primary pulses and search both sides of the locked OGLE clock."""
import numpy as np
from scipy.optimize import minimize_scalar
from astropy.timeseries import LombScargle

SID=1.002737909
YEAR=1/365.25
BANDS={"target":(.755,.785),"low":(.715,.745),"high":(.795,.825)}


def pair(t,f):
    phase=2*np.pi*(t-7000)*f
    return np.column_stack((np.cos(phase),np.sin(phase)))


def mad(y):
    return 1.4826*np.median(abs(y-np.median(y)))


def epochs(t):
    # June gap for the LMC. A season is never divided between training and omission.
    return np.floor((t-5360.)/365.25).astype(int)


def design(t,f,h):
    cols=[]
    for z in np.unique(h):
        sel=h==z
        cols.append(sel)
        if sum(sel)>=12:
            cols.extend([a*sel for a in pair(t,f).T])
    if not any(sum(h==z)>=12 for z in np.unique(h)):
        cols.extend(pair(t,f).T)
    return np.column_stack([*cols,pair(t,2*f),pair(t,3*f)])


def solve(x,y,w):
    a=np.sqrt(w)
    return np.linalg.lstsq(x*a[:,None],y*a,rcond=1.e-9)[0]


def prepare(t,y,e,f):
    n=len(t)
    valid=np.isfinite(t+y+e)&(e>0)
    limit=min(.5,4*np.median(e[valid])) if valid.any() else 0
    valid&=e<=limit
    t,y,e=t[valid],y[valid],e[valid]
    j=np.argsort(t)
    t,y,e=t[j],y[j],e[j]
    h=epochs(t)
    base=dict(records=n,used=len(t),seasons=len(np.unique(h)),err_limit=limit)
    if len(t)<100 or base["seasons"]<4:
        return base,None
    y=y-np.median(y)
    x=design(t,f,h)
    w0=np.clip(np.median(e)/e,.5,2.)**2
    w=w0
    for i in range(4):
        b=solve(x,y,w)
        r=y-x@b
        scale=max(mad(r),np.median(e),.001)
        if i<3:
            w=w0*np.minimum(1.,3*scale/np.maximum(abs(r),1.e-10))
    base.update(span=np.ptp(t),scatter=scale,mederr=np.median(e),down=int(sum(w<w0)))
    return base,(t,y,h,x,w,r)


class Projection:
    def __init__(self,d,sel=None):
        t,y,h,x,w,r=d
        if sel is None:
            sel=np.ones(len(t),bool)
        self.t=t[sel]
        self.sw=np.sqrt(w[sel])
        a=x[sel]*self.sw[:,None]
        u,s,_=np.linalg.svd(a,full_matrices=False)
        self.u=u[:,s>s[0]*1.e-9]
        self.y=self.remove(y[sel]*self.sw)
        self.dof=len(self.y)-self.u.shape[1]-2
        self.sse=self.y@self.y

    def remove(self,m):
        return m-self.u@(self.u.T@m)

    def components(self,g):
        z=self.remove(pair(self.t,g)*self.sw[:,None])
        b=z.T@self.y
        m=z.T@z
        par=np.linalg.solve(m,b)
        return b@par,par,m

    def gain(self,g):
        return self.components(g)[0]

    def refine(self,g,width,interval=(-np.inf,np.inf)):
        # Optimize a small offset to avoid rounding tolerances tied to the base frequency.
        lower,upper=max(-width,interval[0]-g),min(width,interval[1]-g)
        p=minimize_scalar(lambda df:-self.gain(g+df),bounds=(lower,upper),method="bounded",
                          options={"xatol":1.e-10})
        return g+p.x,-p.fun


def search(d,f,project,interval):
    t,y,h,x,w,r=d
    ls=LombScargle(t-7000,r,dy=1/np.sqrt(w),fit_mean=False,center_data=False)
    a,b=interval
    peaks=[]
    step=1/(6*np.ptp(t))
    for low,high in [(a*f,b*f),(f/b,f/a)]:
        grid=np.arange(low,high,step)
        power=ls.power(grid,method="fast",assume_regular_frequency=True)
        idx=np.flatnonzero((power>=np.r_[-np.inf,power[:-1]])&(power>=np.r_[power[1:],-np.inf]))
        for j in idx[np.argsort(power[idx])[-6:]]:
            g,s=project.refine(grid[j],1.5*step,(low,high))
            peaks.append((s,g))
    peaks.sort(reverse=True)
    return peaks


def panels(d):
    t,y,h,x,w,r=d
    seasons=np.unique(h)
    split=seasons[len(seasons)//2]
    return (Projection(d),[(z,Projection(d,h!=z)) for z in seasons],
            [Projection(d,h<split),Projection(d,h>=split)])


def test(d,f,g,panel):
    full,others,halves=panel
    power,b,m=full.components(g)
    amp=np.linalg.norm(b)
    v=b/amp
    reg=np.sqrt(max(0,(full.sse-power)/full.dof)*(v@np.linalg.inv(m)@v))
    leave=np.array([p.components(g)[1] for _,p in others])
    jack=np.std(leave@v)*np.sqrt(len(leave)-1)
    # A second bound retains variability perpendicular to the fitted direction.
    vector=np.sqrt(np.var(leave,axis=0).sum()*(len(leave)-1))
    a,c=[p.components(g)[1]@v for p in halves]
    err=max(reg,jack)
    score=amp/err
    return dict(freq=g,ratio=min(f/g,g/f),power=power,amplitude=amp,cosine=b[0],sine=b[1],
                reg=reg,jk=jack,jk_vector=vector,score=score,vector_score=amp/max(reg,vector),
                first=a,last=c,min_leave=(leave@v).min(),maximum_change=np.linalg.norm(leave-b,axis=1).max(),
                passes=bool(score>=5 and a>0 and c>0))


def aliases(d,f,g,panel):
    full=panel[0]
    rows=[]
    for tag,delta in [("daily",SID),("double",2*SID),("annual",YEAR)]:
        for sign in [-1,1]:
            h,v=full.refine(g+sign*delta,.5/np.ptp(d[0]))
            rows.append(dict(alias=tag,sign=sign,freq=h,power=v,relative=v/full.gain(g)))
    return rows
