"""Independent aperture sums and actual time-domain injections in old exposures."""
from calibrate import *
from spatial import data,prep,maps,T0,PER,F,phase,response,group
from obtain import C,path

def fit(s):
    t,raw,xy,dt,_=data(s)
    yy=group(s)
    # Avoid fitting the lower clock at exactly the same frequency in all years.
    f0=[.76174,.76246,.762049,.762049][yy]
    f1=[7.0062,7.0060,F,F][yy]
    f2=[1.24893,1.2491,1.24940,1.24940][yy]
    fs=np.r_[F,14.01223,f1,2*f1,230/PER,460/PER]
    rng=np.random.default_rng(902+s)
    # An elliptical source different from the search kernel, equal total
    # brightness each year. Two independent phase choices, constant by year.
    alpha=rng.uniform(0,2*np.pi)
    model=profiles(xy,ZERO,np.array([alpha]))[0]
    rid=np.linalg.norm(xy,axis=1)
    # Outer background without fitting pointing or the central waveform.
    ok=np.isfinite(raw).all(axis=0)&(np.nanmedian(raw,axis=0)>1)
    rr=rid[ok]
    aperture=np.column_stack([rr<a for a in (1.2,2.,3.)]).astype(float)
    def sample(flux):
        t1,a,k=prep(t,flux,xy)
        # Point-source estimate and residual sky from an annulus.
        b=a@response(xy[k],ZERO).T
        m=np.isin(t,t1)
        z=flux[m][:,ok]
        z=z-np.median(z,axis=0)
        z-=np.median(z[:,(rr>3.5)&(rr<5.5)],axis=1,keepdims=True)
        return t1,np.c_[b,z@aperture]
    short=t-T0
    t1,z=sample(raw)
    slow=maps(t1,z,dt,np.array([f0,f2]),3.)
    fast=maps(t1,z,dt,fs,.29)
    test=[]
    for scale,offset in [(.5,.3),(1.,2.4)]:
        m=(.59*np.cos(2*np.pi*F*short+offset)*np.sinc(F*dt)
           +.28*np.sin(2*np.pi*14.01223*short-offset)*np.sinc(14.01223*dt))
        tx,zx=sample(raw+.90*scale*m[:,None]*model)
        test.append(maps(tx,zx,dt,fs[:2],.29))
    # Full local frequency profile in short-cadence data, free quadratures.
    ff=np.linspace(F-.008,F+.008,161)
    zoom=maps(t1,z,dt,ff,.29)
    return dict(slow=slow,fast=fast,test=np.array(test),weight=dt*len(t1),zoom=zoom,ff=ff)

def read(s):
    dest=C/f'compare-{s}.npz'
    if not dest.exists():
        np.savez_compressed(dest,**fit(s))
    return dict(np.load(dest))

def summary(S):
    a=[read(s) for s in S]
    def combine(k):
        z=np.average([j[k] for j in a],axis=0,weights=[j['weight'] for j in a])
        return np.linalg.norm(z,axis=-2)
    v=combine('zoom')
    return combine('slow'),combine('fast'),combine('test'),v.max(axis=0),a[0]['ff'][v.argmax(axis=0)]

if __name__=='__main__':
    for g in OLD:
        print(g)
        for a in summary(g):
            print(a.round(5))
