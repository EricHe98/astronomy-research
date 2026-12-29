"""Rebuild the seven-track validation from the saved detector read blocks."""
from reserve import *
from forecast import *
from search import *
from scipy.ndimage import gaussian_filter,median_filter
from functools import lru_cache
def block(r,j):
 f=C/(r+f'-raw{j}.npy')
 cube=np.load(f).astype('f4')
 ph,sc=headers(r)
 # Fit each disjoint ramp group separately. Flag saturation and large jumps.
 dt=ph['TFRAME']
 N=len(cube)
 x=np.arange(N)-(N-1)/2
 slope=(x@cube.reshape(N,-1)).reshape(cube.shape[1:])/(dt*(x@x))
 diff=np.diff(cube,axis=0)
 bad=(cube.max(0)>57000)|(cube.min(0)<1000)|(np.max(np.abs(diff-diff.mean(0)),axis=0)>120)
 slope[bad]=np.nan
 return slope.astype('f4')
def reduce(r):
 f=C/(r+'-reduced.npz')
 if not f.exists():
  xy,h,sc=where(r)
  x,y,X,Y=bbox(xy,sc['NAXIS1'])
  v=np.array([block(r,j) for j in range(10)])
  j=h['EXPSTART']+(np.arange(10)+.5)*h['EFFINTTM']/10/DAY
  np.savez_compressed(f,s=v,t=j,q=~np.isfinite(v),cal=sc.tostring(),ctr=xy,org=[x,y])
 return dict(np.load(f))
def center_part(d,w,b,S):
 # Mask absent sectors for ring alignment.
 from scipy.ndimage import distance_transform_edt
 phi=np.arange(720)*np.pi/360
 r=np.arange(38000,49901,50.)
 M=mapping(d,w,b,S)
 off=np.zeros(2)
 A=np.column_stack([np.ones(len(phi)),uv(phi),uv(2*phi)])
 R=sample(d,w,np.mean(b),np.mean(S,axis=0),r[None,:],phi[:,None],m=M)
 u=np.nanmedian(d['s'],axis=0)
 good=np.isfinite(u)
 yy,xx=distance_transform_edt(~good,return_distances=False,return_indices=True)
 u=u[yy,xx]
 out=[]
 for k in range(3):
  z=map_coordinates(u,(R+off).transpose(2,0,1)[::-1],order=1,cval=np.nan)
  pair=[]
  for left,right,base in [(40600,43500,42250),(43800,46600,45100),(46700,49100,47900)]:
   use=(r>=left)&(r<=right)
   x=r[use]
   v=z[:,use]
   v=v-v[:,0,None]-(v[:,[-1]]-v[:,[0]])*((x-x[0])/(x[-1]-x[0]))
   sc=np.nanmedian(v.max(1))
   v=v.clip(0,3*max(.01,sc))
   ok=(v.sum(1)>max(1e-4,3*sc))
   if ok.sum()<60:pair.append(np.full(5,np.nan));continue
   delta=(x-base)@v[ok].T/v[ok].sum(1)
   coef=least_squares(lambda c:A[ok]@c-delta,np.zeros(5),loss='soft_l1',f_scale=100).x
   pair.append(coef)
  out.append(np.array(pair))
  add=np.nanmean(out[-1][:2,1:3],axis=0)
  if not np.isfinite(add).all():raise ValueError('No ring centering')
  off+=sample(d,w,b.mean(),S.mean(axis=0),np.linalg.norm(add),np.arctan2(add[1],add[0]),m=M)-(d['ctr']-d['org'])
 return off,np.array(out)
def smooth(v,mask):
 def gauss(w,r):return gaussian_filter(w,(0,r,r))
 def filt(v,w,r):return gauss(v*w,r)/gauss(w,r).clip(.05)
 # robust scale in residuals around each predicted orbit, no target input
 w=mask.astype('f4')
 v=np.where(mask,v,0.)
 v=v-filt(v,w,3)
 v=filt(v,w,.88)
 v[gauss(w,.88)<.65]=np.nan
 return v
def export(r):
 d=reduce(r)
 return process(d,2)
def process(d,k):
 w=WCS(fits.Header.fromstring(str(d['cal'])),fix=False)
 t=Time(d['t'],format='mjd',scale='utc').tdb.mjd
 a,b,S=geometry(k,t)
 m=mapping(d,w,b,S)
 fix,h=center_part(d,w,b,S)
 v=d['s']
 med=np.nanmedian(v,axis=0)
 z=v-med
 rr=np.arange(54400.,57901.,175)
 phi=np.arange(1800)*np.pi/900
 pos=sample(None,None,b.mean(),S.mean(axis=0),rr[:,None],phi[None,:],fix,m)
 def polar(v):
  return np.stack([map_coordinates(u,pos.transpose(2,0,1)[::-1],order=1,cval=np.nan) for u in v])
 noise=mad(polar(z),axis=(1,2),keepdims=True)
 v=smooth(np.clip(z/noise,-5,5),np.isfinite(z))
 return dict(a=a,b=b,S=S,m=m,fix=fix,h=h,z=polar(v),t=t,rr=rr,noise=noise.ravel())
def cache(r):
 f=C/(r+'-polar.npz')
 if not f.exists():np.savez_compressed(f,**export(r))
 return dict(np.load(f))
