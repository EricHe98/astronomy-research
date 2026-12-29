"""Positions from Pluto alone, then photometry at predicted relative offsets."""
from geometry import *
import warnings
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares
warnings.simplefilter("ignore",FITSFixedWarning)

def stamp(a,p,r):
 x,y=np.rint(p).astype(int)
 if min(x,y,a.shape[1]-x-1,a.shape[0]-y-1)<r:raise ValueError('edge')
 return a[y-r:y+r+1,x-r:x+r+1],np.array([x,y])

def center(a,p,primary=True):
 # Saturated core and charge bleeding along detector columns. Minimize
 # differences across the image using unbled left and right wings only.
 r=72 if primary else 11
 q,u=stamp(a,p,r)
 q=np.maximum(q,1.)
 extent=5 if primary else 3
 j,i=np.mgrid[-extent:extent+1,-extent:extent+1]
 y,x=np.unravel_index(gaussian_filter(np.minimum(q,6e4),2.8 if primary else .8).argmax(),q.shape)
 start=np.array([x,y],float)
 if not primary:start=np.array(p)-u+r
 x,y=start
 width=5 if primary else 3
 # Sample an annular sector across each wing.
 yy,xx=np.mgrid[-width-1:width+2,width-1:width+4]
 def res(d):
  f=lambda s:map_coordinates(q,[y+d[1]+s*yy,x+d[0]+s*xx],order=1,mode='nearest')
  return np.log(f(1)/f(-1)).ravel()
 sol=least_squares(res,[0.,0.],bounds=(-3,3),loss='soft_l1',f_scale=.2)
 return u-r+start+sol.x

def locate(hd,vec):
 a=hd['SCI'].data
 w=WCS(hd['SCI'].header,hd)
 h=hd[0].header
 xy=np.array(w.all_world2pix(h['RA_TARG'],h['DEC_TARG'],0))
 pl=center(a,xy)
 sky=np.array(w.all_pix2world(*pl,0))
 pos=w.all_world2pix(sky+vec[10:16].reshape(3,2)/[3600*np.cos(np.deg2rad(sky[1])),3600],0)
 char=center(a,pos[0],False)
 return pl,pos,char-pos[0],pl-xy

def centroid(q,p):
 y,x=np.indices(q.shape)
 xy=np.array(p)
 for i in range(6):
  d=(x-xy[0])**2+(y-xy[1])**2
  w=np.exp(-d/3)*np.clip(q,-100,1600)
  den=max(2.,w.sum())
  step=np.array([((v-xy[j])*w).sum()/den for j,v in enumerate([x,y])])
  xy=np.clip(xy+np.clip(step*1.5,-1.,1.),p-3,p+3)
 return xy

def point(a,p):
 r=11
 q,u=stamp(a,p,r)
 cen=p-u+r
 y,x=np.indices(q.shape)
 z=np.hypot(x-cen[0],y-cen[1])
 sky=(z>=5)&(z<9)
 X=np.column_stack([np.ones(x.size),x.ravel()-r,y.ravel()-r])
 for i in range(3):
  A=X[sky.ravel()]
  coeff=np.linalg.lstsq(A,q[sky],rcond=None)[0]
  sub=q-(X@coeff).reshape(q.shape)
  sd=1.4826*np.median(abs(sub[sky]))+1
  sky&=abs(sub)<3.5*sd
 c=centroid(sub,cen)
 d=np.hypot(x-c[0],y-c[1])
 def aper(rad):return np.sum(sub*np.clip(rad+.5-d,0,1))
 f=aper(2.6)
 return np.r_[c-cen,f,aper(1.4),aper(3.7),np.max(sub[d<=2]),sd,coeff[0]]
# Empirical F350LP radial profile of low-background 2015 images at 1/4-pixel spacing.
R=np.arange(.125,5,.25)
PROFILE=np.array([.2116,.1901,.15,.1172,.075,.0509,.0336,.0234,.0182,.014,.0115,.0092,.007,.0043,.0033,.0023,.0015,.0009,.0005,.0003])
Y,X=np.mgrid[-7:8,-7:8]
DESIGN=np.stack([np.ones_like(X),X,Y,X**2,Y**2,X*Y],axis=-1)
def phot(patch,offset):
 d=np.hypot(X-offset[0],Y-offset[1])
 ps=np.interp(d,R,PROFILE,right=0)
 take=d<=5.9
 yy=patch[take]
 cols=np.column_stack([ps[take],DESIGN[take]])
 sky=np.median(yy)
 floor=max(5.,np.sqrt(max(0,sky)+10))
 m=np.ones(len(yy),bool)
 for _ in range(4):
  f=np.linalg.lstsq(cols[m],yy[m],rcond=None)[0]
  res=yy-cols@f
  s=max(1.4826*np.median(abs(res)),floor)
  m=abs(res)<4*np.sqrt(s*s+np.maximum(0,f[0])*cols[:,0])
 # An aperture at the same position, background measured in an outer annulus.
 v=np.clip(2.4-d,0,1)
 bg=patch[(d>=4)&(d<6)]
 ap=np.sum(v*(patch-np.median(bg)))/(v*ps).sum()
 return np.r_[f[0],ap,s,int(np.sum((~m)&(cols[:,0]>.035))),floor]
def sector(a,p):
 patch,xy=stamp(a,p,7)
 return phot(patch,p-xy)
def snapshot(row,vec):
 with fits.open(image(row),memmap=False) as h:
  a=h['SCI'].data;dq=h['DQ'].data;hd=h['SCI'].header
  pl,pos,cc,shift=locate(h,vec)
  out=[float(row['seconds']),hd['PHOTFLAM']*1e20,*pl,*shift,*cc]
  for i,p in enumerate(pos[1:]):
   v=point(a,p)
   q=p+v[:2]
   bits,xy=stamp(dq,q,7)
   flag=np.bitwise_or.reduce(bits[np.hypot(X-q[0]+xy[0],Y-q[1]+xy[1])<=1.5])
   out.extend([*v[:2],v[6],int(flag),*sector(a,q),sector(a,p+[.15,.2])[0],np.linalg.norm(p-pl),np.linalg.norm(p-pos[0])])
  return np.array(out)
def reduce(pid):
 geo=geometry(pid)
 rows=[]
 for r in list_of([pid]):
  rows.append(np.r_[geo[r['root']],snapshot(r,geo[r['root']])])
 m=np.vstack(rows);np.save(C/f'stats{pid}.npy',m)
 return m
