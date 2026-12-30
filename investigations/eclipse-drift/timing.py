"""Timing in seconds against integer-cycle linear ephemerides. Times are BTJD."""
import numpy as np
from scipy.optimize import least_squares
DAY=86400
EPH={'DE':(-4215.445957,.3641393156),'RR':(-5476.9515,.303703648),'AA':(-13803.65075,.2615397362), "GK":(-14456.16237,.3443308426)}
def clean(a,pdc=False):
    t,y,e,b,s,q=a
    if pdc:y,e=b,s
    ok=np.isfinite(t+y+e)&(e>0)&(q==0)
    return t[ok],y[ok],e[ok]
def blind(a):
    from astropy.timeseries import BoxLeastSquares
    from scipy.ndimage import median_filter
    t,y,e=clean(a)
    y=(y-median_filter(y,size=85))/np.median(e)
    z=BoxLeastSquares(t,np.clip(y,-150,8))
    f=np.arange(1/.48,1/.18,.00085)
    b=z.power(1/f,[.006,.012,.018,.024],oversample=8)
    j=b.power.argmax()
    return b.period[j],b.transit_time[j],b.depth_snr[j]

def windows(a,ep,pdc=False,radius=3200,degree=2,inner=1400):
    t,y,e=clean(a,pdc)
    t0,p=ep
    n=np.rint((t-t0)/p)
    x=(t-t0-n*p)*DAY
    med=np.median(y)
    good=abs(x)<=radius
    x,n,y,e=[v[good] for v in (x,n,y,e)]
    out=[]
    for k in np.unique(n):
        i=n==k; u=x[i]; z=y[i]; w=e[i]; b=abs(u)>inner
        if min(sum(u<-inner),sum(u>inner))<4 or min(sum((u<0)&~b),sum((u>0)&~b))<4:continue
        for _ in range(3):
            if b.sum()<10:break
            model=np.polyval(np.polyfit(u[b]/radius,z[b],degree,w=1/w[b]),u/radius)
            b&=abs(z-model)<5*w
        if b.sum()<10 or np.median(model)<.5*med:continue
        out.append(np.array([u,n[i],(model-z)/med,w/med]))
    return np.hstack(out)
def ramp(x,d):
    # primitive of a linear contact of length d and midpoint zero
    a=np.clip(x+d/2,0,d)
    return a*a/(2*d)+np.maximum(x-d/2,0)
def profile(x,dt,width,ing):
    u=width/2-np.abs(x)
    return (ramp(u+dt/2,ing)-ramp(u-dt/2,ing))/dt
def shape_fit(v,dt,start=None,limit=350):
    x,n,y,e=v
    if start is None:
        centers=np.arange(-1350,1351,60)
        z=np.array([np.median(y[abs(x-k)<70]) for k in centers])
        depth=max(.003,np.nanpercentile(z,90))
        core=centers[z>depth*.5]
        m=np.median(core) if len(core) else 0.
        start=[np.clip(m,-limit*.9,limit*.9),np.clip(60*len(core),400,2150),140,np.clip(depth,.003,1.1)]
    def fun(p):
        center,w,d,f=p
        return (y-f*profile(x-center,dt,w,d))/e
    res=least_squares(fun,start,bounds=([-limit,260,5,0],[limit,2400,850,1.5]),x_scale='jac',loss='soft_l1',f_scale=2)
    assert res.success
    return res.x,np.sqrt(np.diag(np.linalg.pinv(res.jac.T@res.jac))),res.cost
