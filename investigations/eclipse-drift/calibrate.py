"""Test the absolute time, period search and timing of two-minute data."""
import numpy as np
from timing import EPH, DAY, windows, shape_fit, blind, clean

def inject(x,dt,center,width,ingress,u):
    # Straight limb crossing a circular, linearly limb-darkened emitter.
    z=np.clip(2*(width/2-abs(x[:,None]+dt*((np.arange(21)+.5)/21-.5)-center))/ingress,-1,1)
    uniform=(np.arcsin(z)+z*np.sqrt(1-z*z)+np.pi/2)
    limb=np.pi/2*(z-z**3/3+2/3)
    return (((1-u)*uniform+u*limb)/(np.pi*(1-u/3))).mean(axis=1)

def calibration(data, repeat=32):
    for name in ('AA3','AA5','GK50'):
        a=data[name]; p,t,_=blind(a)
        ep=EPH[name[:2]]
        # Recenter the trial fit from the period search for comparison with the printed AA Dor epoch.
        n=np.rint((t-ep[0])/ep[1])
        difference=(t-ep[0]-ep[1]*n)*DAY
        assert abs(p/ep[1]-1)<.002 and abs(difference)<300
        pars,err,_=shape_fit(windows(a,ep),120)
        print('benchmark',name,round(p,8),np.round(pars,3),round(err[0],2))
        if name.startswith('AA'):
            original=(ep[0]+ep[1]*n+1318.0846307)
            print('vs Baran (s)',round((original-round(original/.2615397323)*.2615397323)*DAY+pars[0],2))
            assert abs(pars[0])<5
    rng=np.random.default_rng(638)
    for dep in (.01,.04,.10):
        tests=[]
        for i in range(repeat):
            a=data[('AA5','AA3')[i%2]]
            t0,p=EPH['AA']
            t0+=rng.choice([1,-1])*p*rng.uniform(.221,.279)
            v=windows(a,(t0,p),radius=3000)
            # Exclude primary and reflection minimum by geometry alone.
            assert np.min(abs(((t0-EPH['AA'][0]+p/4)%(p/2)-p/4)))*DAY>4000
            h,s,_=shape_fit(v,120)
            actual=rng.uniform(-115,115) if i%3==2 else (0,60)[i%3]
            w=rng.uniform(660,1530); d=rng.uniform(45,200)
            v[2]+=dep*inject(v[0],120,actual,w,d,rng.uniform(.1,.8))
            r,e,_=shape_fit(v,120)
            tests.append((r[0]-actual,h[3]/max(s[3],1.e-12) if h[3]>.001 else 0,actual,r[3]/e[3]))
        diff,empty,shift,snr=np.array(tests).T
        stats=[np.median(diff[shift==v]) for v in [0,60]]
        print('inject',dep,len(diff), 'bias,abs68,stationary,+60',np.round([np.median(diff),np.percentile(abs(diff),68),*stats],2),'empty >5',sum(empty>5),'rec >5',sum(snr>5))
        assert max(abs(np.median(diff)),*np.abs(stats))<5
if __name__=='__main__':
    from obtain import BENCH,read
    calibration({k:read(k) for k in BENCH})
