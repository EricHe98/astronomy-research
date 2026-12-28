"""Extract curved disk ridges without input feature positions."""
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d as blur
from stis import r,z,median,C
def spine(image,mode=0):
 # Smooth along the disk only. Simultaneous robust vertical fits for the columns.
 finite=np.isfinite(image)
 w=blur(finite*1.,1.5,axis=1)
 d=blur(np.nan_to_num(image),1.5,axis=1)/np.maximum(.001,w)
 g=(w>.35)&(np.abs(z[:,None])<.39)
 valid=(g.sum(0)>=16)&((g&(np.abs(z[:,None])<.12)).sum(0)>=5)&(abs(r)>.48)&(abs(r)<3.9)
 h=np.full(len(r),np.nan)
 if not valid.any():return h
 x=z[None,:]; y=d[:,valid].T; use=g[:,valid].T
 y=y/np.maximum(1e-5,np.max(abs(y)*use,axis=1))[:,None]
 par=np.tile([1.,0,.10,0],(len(y),1))
 for _ in range(16):
  a,b,s,c=par.T[:,:,None]
  u=(x-b)/s
  k=1/(1+u*u) if mode else np.exp(-u*u/2)
  dk=2*k*k if mode else k
  m=a*k+c
  J=np.stack([k,a*dk*u/s,a*dk*u**2/s,np.ones_like(k)],axis=2)
  wj=J.swapaxes(1,2)*(use/np.hypot(1,(y-m)/.12))[:,None,:]
  delta=np.linalg.solve(wj@J+1e-5*np.eye(4),wj@(y-m)[:,:,None])[:,:,0]
  par+=np.clip(delta,[-.4,-.055,-.034,-.4],[.4,.055,.034,.4])*.82
  par=np.clip(par,[0,-.24,.05,-1.5],[3,.24,.21,1])
 a,b,s,c=par.T
 h[valid]=np.where((a>.18)&(abs(b)<.239),b,np.nan)
 return h
def peaks(h,side=1):
 x=r*side
 j=np.argsort(x);x=x[j];h=h[j];g=np.isfinite(h)
 if g.sum()<4:return np.empty((0,3))
 hh=blur(np.interp(x,x[g],h[g]),2.)
 k,props=find_peaks(hh,distance=10,prominence=.012)
 out=[]
 for i,p in zip(k,props['prominences']):
  if x[i]<.65 or x[i]>3.6 or not g[i] or hh[i]<.009: continue
  a,b,c=hh[i-1:i+2]
  out.append([x[i]+.0125*(a-c)/(a-2*b+c),b,p])
 return np.array(out).reshape(-1,3)
if __name__=='__main__':
 import stis,sys
 years=list(map(int,sys.argv[1:]))
 images=[stis.reduce(years,s) for s in [3,1]]
 for year,a,b in zip(years,*images):
  for frames in [a,b,np.concatenate([a,b])]:
   h=spine(median(frames))
   print(year,len(frames),np.round(peaks(h).T,3).tolist(),np.round(peaks(h,-1)[:,0],2))
