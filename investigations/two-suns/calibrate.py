"""Photometric calibration on controls excluded from the binary-star sample."""
from eclipses import measure, profile
from orbits import DAY,ref
import numpy as np
from obtain import CACHE

FLOOR={34:(6.,18.),35:(4.,9.)}
SEASONS=(14,41,54,74,81)
def inject(n,sec):
 x=np.load(CACHE/f'control-{n}-{sec}.npy')
 rng=np.random.default_rng(110000+n*100+sec)
 times=np.linspace(x[0,0]+1.1,x[-1,0]-1.1,18)
 depth=[.405,.37] if n==34 else [.34,.215]
 # Use a common position grid and different rotations across the two types.
 # In the resampling below never use the same cadence range for both.
 for k in (0,1):
  h,f=profile(n,k,'mock')
  for j,t in enumerate(times):
   c=round((t-ref(n,k,0))/(ref(n,k,1)-ref(n,k,0)))
   z=x[abs(x[:,0]-t)<3*h].copy()
   dt=rng.uniform(-660.,660.)
   stretch=rng.uniform(.985,1.015)
   y=z[:,1]
   scale=np.nanmedian(y) if len(y) else 0.
   z[:,1]-=depth[k]*scale*f((z[:,0]-t-dt/DAY)/stretch,120./DAY/stretch)
   z[:,0]+=ref(n,k,c)-t
   r=measure(n,k,c,z,'tess')
   yield (n,sec,k,j,t,dt,stretch,r.get('sec',np.nan)-dt,r.get('err',np.nan),r.get('depth',np.nan))
def calibrate():
 return np.array([row for n in [34,35] for sec in SEASONS for row in inject(n,sec)])
def recovery(cal,n,k):
 a=cal[(cal[:,0]==n)&(cal[:,2]==k)]
 good=a[np.isfinite(a[:,7])]
 y,e=good[:,7:9].T
 return np.array([len(a),len(y),np.mean(y),np.std(y),np.median(e),np.sqrt(np.mean((y/e)**2)),sum(abs(y)<2*e),np.max(abs(y))])
def inflation(cal,n,k):
 return max(1.,recovery(cal,n,k)[5])
