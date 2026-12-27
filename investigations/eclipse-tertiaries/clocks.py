"""Two eclipse clocks, in seconds relative to Xu et al.'s tabulated linear ephemeris."""
import numpy as np
from scipy.optimize import least_squares,minimize_scalar
from geometry import delay,orbit,EPOCH,TAU,LIGHT
REF=58124.03145
INNER=.380167
SEC=86400.
def published(t,z):
 d=(t-53193.824274)/365.25
 return delay(t,z)+z[:,9,None]+z[:,10,None]*d+z[:,11,None]*d**2
def timing(tim,model='free'):
 t,oc,err=tim.T
 season=np.floor((t-53193+100)/365.25)
 w=np.hypot(SEC*err,50.)**-2
 for s in set(season):
  mask=season==s
  w[mask]/=1+sum(w[mask])*45**2
 def basis(t,z=None):
  u=(t-EPOCH)/365.25
  B=np.c_[np.ones(len(u)),u,u*u]
  if z is not None:B=np.c_[B,np.array(orbit(t,np.array([*z[:2],0.,z[2]]))).T]
  return B
 def linear(z):
  A=basis(t,z)
  b=np.linalg.lstsq(A*np.sqrt(w[:,None]),oc*SEC*np.sqrt(w),rcond=None)[0]
  return b,(oc*SEC-A@b)*np.sqrt(w)
 z=None
 if model=='free':
  candidates=[least_squares(lambda z:linear(z)[1],[p,.35,m],bounds=([1300,.01,-15],[3000,.9,15]))for p in [1600,1974,2350]for m in (0,3)]
  z=min(candidates,key=lambda a:a.cost).x
 b,res=linear(z)
 return lambda t:basis(t,z)@b,z,b,res@res

def eclipses(d,dt,width=.15,slope=False):
 # Fit each type of eclipse separately in 4-day blocks. Fold the integration midpoints.
 t=d[:,0]
 k=np.round((t-REF)/INNER*2)
 ph=(t-REF)/INNER-k/2
 blocks=np.floor((t-t[0])/4)
 rows=[]
 for j in np.unique(blocks):
  out=[]
  for sec in [0,1]:
   ix=(blocks==j)&(k%2==sec)&(abs(ph)<width)
   if ix.sum()<22:break
   x=ph[ix]
   offsets=(np.arange(9)-4)/9*dt/INNER
   for y in d[ix,1:].T:
    y=y/np.median(y)
    def f(s):
     v=(x[:,None]+offsets-s/(SEC*INNER))/width
     B=np.array([np.mean(v**i,axis=1) for i in ([0,1,2,4,6,8] if slope else [0,2,4,6,8])]).T
     res=y-B@np.linalg.lstsq(B,y,rcond=None)[0]
     return res@res
    out.append(minimize_scalar(f,method='bounded',bounds=(-1600,2500)).x)
  if len(out)==4:rows.append([np.mean(t[blocks==j]),*out])
 return np.array(rows)
