from reg import *
from scipy.ndimage import gaussian_filter1d
def uv(theta):
 return np.stack([np.cos(theta),np.sin(theta)],axis=-1)
def mapping(d,w,b,S):
 # Fit local SIP inverse on the field to avoid a full WCS call per voxel
 sc=fits.Header.fromstring(str(d['cal']))
 r=np.arange(-10.,10.01,.8)
 o=np.stack(np.meshgrid(r,r),axis=-1).reshape(-1,2)
 m=np.linalg.lstsq(polys(o),predict(w,sc,o,d['org']),rcond=None)[0]
 return m
def polys(o):
 x,y=(o/10).T
 return np.column_stack([x**i*y**j for i in range(5) for j in range(5-i)])
def sample(d,w,b,S,r,phi,fix=np.zeros(2),m=None):
 if m is None:m=mapping(d,w,b,S)
 xy=(uv(phi)@S.T)*(r*RAD/b)[...,None]
 return (polys(xy.reshape(-1,2))@m+fix).reshape(*xy.shape)
def unwrap(d,w,b,S):
 q=d['q']
 v=np.nanmedian(np.where((q&~np.uint32(4))==0,d['s'],np.nan),axis=0)
 phi=np.arange(720)*np.pi/360
 R=np.arange(39000,55001,50)
 pos=sample(d,w,np.mean(b),np.mean(S,axis=0),R[None,:],phi[:,None])
 good=np.isfinite(v)
 c=pos.transpose(2,0,1)[::-1]
 z=map_coordinates(np.nan_to_num(v),c,order=3)/map_coordinates(good.astype(float),c,order=3).clip(.4)
 return R,phi,z

def center(d,w,b,S):
 # Find alpha-beta and the inner ridge centroids. The ensemble mean radial profile
 # sets the zero point, not a modeled ratio of ring brightnesses.
 phi=np.arange(360)*np.pi/180
 r=np.arange(38000,49901,50.)
 M=mapping(d,w,b,S)
 out=[]
 off=np.zeros(2)
 A=np.column_stack([np.ones(len(phi)),uv(phi),uv(2*phi)])
 R=sample(d,w,b.mean(),S.mean(axis=0),r[None,:],phi[:,None],m=M)
 u=np.nanmedian(np.where((d['q']&1)==0,d['s'],np.nan),axis=0)
 # Fill any isolated holes before interpolation.
 u=np.where(np.isfinite(u),u,median_filter(np.nan_to_num(u),3))
 for k in range(2):
  z=map_coordinates(u,(R+off).transpose(2,0,1)[::-1],order=1)
  # Composite alpha-beta and inner rings
  pair=[]
  for left,right,base in [(40600,43500,42250),(43800,46600,45100),(46700,49100,47900)]:
   use=(r>=left)&(r<=right)
   x=r[use]
   v=z[:,use]
   v=v-v[:,0,None]-(v[:,[-1]]-v[:,[0]])*((x-x[0])/(x[-1]-x[0]))
   v=v.clip(0,30)
   y=(x-base)@v.T/v.sum(1).clip(.1)
   coef=least_squares(lambda c:A@c-y,np.zeros(5),loss='soft_l1',f_scale=100).x
   pair.append(coef)
  out.append(np.array(pair))
  add=np.mean(out[-1][:2,1:3],axis=0)
  off+=sample(d,w,b.mean(),S.mean(axis=0),np.linalg.norm(add),np.arctan2(add[1],add[0]),m=M)-(d['ctr']-d['org'])
 return off,np.array(out)
