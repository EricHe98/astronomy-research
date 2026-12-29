"""Amplitude and coherence sensitivity with real detector backgrounds."""
import numpy as np
from search import Search, BANDS, blind, assess

P0=np.array([9.937,11.17,7.64])
def inject(t,period,rng,n,brief=False):
    """A sharp leading face and longer trailing wing, with changing depths."""
    f=24/period
    u=(t-t.min())[:,None]*f+rng.random(n)[None,:]
    j=np.floor(u+.5).astype(int)
    shape=(j.max()+1,n)
    col=np.arange(n)
    phi=u-j-rng.normal(0,.025,shape)[j,col]
    widths=rng.uniform(.022,.062,n)
    depth=rng.uniform(.5,1.5,shape)*(rng.random(shape)>.2)
    y=-np.exp(-.5*(phi/np.where(phi<0,widths,widths*1.9))**2)*depth[j,col]
    if brief:
        t0=rng.uniform(t.min(),t.max()-6,n)
        y*=((t[:,None]>=t0)&(t[:,None]<t0+6))
    return y

def sensitivity(controls,noise,n=12):
    """Conditional recovery, assuming the other centers are known."""
    rng=np.random.default_rng(713)
    null=[]
    results=[]
    for data in controls:
        back=Search(data)
        counts=[]
        fits=[]
        for idx,band in enumerate(BANDS.values()):
            s=Search(data,24/np.delete(P0,idx))
            g=s.grid(band)
            m=s.matrix(g)
            counts.append(s.scores(m).max())
            for brief in [False,True]:
                y=inject(s.t,P0[idx],rng,n,brief)
                sim=(m@(s.r[:,None]/s.s)).reshape(-1,1)
                pulse=m@(s.w[:,None]*y)/noise
                for depth in [3,6,10,15]:
                    z=((sim+pulse*depth).reshape(len(g),2,n)**2).sum(1)
                    fits.append((z.max(0)>=25)&(np.abs(g[z.argmax(0)]-24/P0[idx])<=1/s.span))
        null.append(counts)
        results.append(fits)
    return np.array(null),np.array(results).reshape(len(controls),3,2,4,n).sum(axis=(0,-1))

def report(sec,d,ctrl):
    print('blind',sec,np.round(blind(d),4))
    for k,v in assess(d).items():print(k,np.round(v,4))
    if ctrl:
        a,b=sensitivity(ctrl,Search(d).s)
        print('field',np.round(a.max(0),3),(a>=25).sum(0),np.where(a.max(1)>=25)[0])
        print('recovery',b)
