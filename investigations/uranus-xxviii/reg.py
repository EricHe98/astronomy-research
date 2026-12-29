from obtain import *
from geometry import *
from scipy.ndimage import map_coordinates,median_filter,gaussian_filter
from scipy.optimize import least_squares
def load(root):
 n=0 if root.startswith('jw06379') else 1
 with np.load(C/(root+'.npz')) as source:d=dict(source)
 sc=fits.Header.fromstring(str(d['cal']))
 w=WCS(sc,fix=False)
 xy=d['ctr']-d['org']
 t=Time(d['t'][:,1],scale='utc',format='mjd').tdb.mjd
 a,b,S=geometry(n,t)
 wt=np.linalg.inv(w.pixel_scale_matrix*3600)
 return d,w,xy,t,a,b,S,wt
def predict(w,sc,off,org):
 ra,dec=sc['MT_RA'],sc['MT_DEC']
 return np.array(w.all_world2pix(ra+off[...,0]/3600/np.cos(np.deg2rad(dec)),dec+off[...,1]/3600,0)).T-org

def positions(n,d,w,t,codes):
 sc=fits.Header.fromstring(str(d['cal']))
 return np.array([predict(w,sc,known(n,t,i),d['org']) for i in codes])
def clean(d):
 v=np.where((d['q']&~np.uint32(4))==0,d['s'],np.nan)
 a=v-np.nanmedian(v,axis=0)
 return a

def locate(v,x,y,pix=16):
 # find peak, then center with a smooth kernel
 ix,iy=np.rint([x,y]).astype(int)
 if min(ix,iy,*np.array(v.shape)-1-[iy,ix])<pix:return np.full(4,np.nan)
 a=v[iy-pix:iy+pix+1,ix-pix:ix+pix+1]
 med=np.nanmedian(a)
 g=gaussian_filter(np.nan_to_num(a-med,nan=0).clip(-1.,np.nanpercentile(a,99.6)),1.25)
 _,i=np.unravel_index(np.argmax(g),a.shape)
 j,i=np.unravel_index(np.argmax(g),a.shape)
 J,I=np.indices(a.shape)
 for _ in range(12):
  r2=(I-i)**2+(J-j)**2
  h=np.where(np.isfinite(a),np.exp(-r2/10.),0)
  weight=h*(np.nan_to_num(a,nan=med)-med)
  if weight.sum()<=0:return np.full(4,np.nan)
  i=(weight*I).sum()/weight.sum();j=(weight*J).sum()/weight.sum()
 return np.array([ix+i-pix,iy+j-pix, weight.sum(),g.max()])

def astrom(root):
 n=roots.index(root)//10
 d,w,xy,t,a,b,S,wt=load(root)
 z=positions(n,d,w,t,ANCHORS)
 v=clean(d)
 pos=np.array([[locate(frame,x,y) for frame,(x,y) in zip(v,target)] for target in z])
 def deproj(p):
  off=(p-xy)@np.linalg.inv(wt).T
  return (np.linalg.inv(S)@off[...,None])[...,0]
 a1=deproj(z);a2=deproj(pos[:,:,:2])
 rad=(np.linalg.norm(a2,axis=-1)-np.linalg.norm(a1,axis=-1))/.0306
 az=(np.rad2deg(np.arctan2(a2[...,1],a2[...,0])-np.arctan2(a1[...,1],a1[...,0]))+180)%360-180
 return pos,z,rad,az
