"""Archive-derived ridge strips, injection recovery and empirical blank tests."""
import numpy as np
from scipy.ndimage import map_coordinates
from stis import reduce,r,z,median,U,V,C
from ridge import spine,peaks

def strips(years):
 return np.array([np.concatenate([reduce(years,s,ref=b) for s in (3,1)],axis=1) for b in [False,True]],dtype=np.float32)
def recovery(cubes):
 rng=np.random.default_rng(5233)
 tests=[];null=[]
 for j,epoch in enumerate(cubes[0]):
  back=median(epoch)[:,::-1]
  for sign in (1,-1):
   data=back if sign==1 else back[::-1]
   pk=peaks(spine(data))
   null.append((j,sign,pk))
   target=rng.uniform(1.1,2.85,40)
   for i,x0 in enumerate(target):
    height=[.045,.085][i%2]
    a,b=rng.uniform(.26,.48,2)
    u=np.clip((U-x0)/np.where(U<x0,a,b),-1,1)
    # Compact asymmetric warp transported through real opposite-side residuals.
    co=np.indices(data.shape,dtype=float)
    co[0]-=height*np.cos(np.pi/2*u)**2/.025
    image=map_coordinates(data,co,order=1,cval=np.nan)
    peaks_inj=peaks(spine(image))
    err=min(peaks_inj[:,0]-x0,key=abs,default=np.inf)
    tests.append((j,sign,height,x0,err,np.any(np.abs(pk[:,0]-x0)<.15)))
 return null,np.array(tests)
def report(cubes):
 null,t=recovery(cubes)
 for j,s,p in null:print('NW',j,s,p.round(3).T.tolist())
 for a in [.045,.085]:
  q=t[t[:,2]==a]
  m=abs(q[:,4])<.15
  print('warp',a,len(q),m.sum(),'error',np.round(np.percentile(q[m,4],[16,50,84]),3),'chance positions',q[:,5].sum())
if __name__=='__main__':
 cubes=strips([2010,2011,2017])
 np.save(C/'cal.npy',cubes)
 report(cubes)