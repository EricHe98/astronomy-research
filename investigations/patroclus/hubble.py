"""Fit Hubble doubles without supplying separation, phase, orientation or contrast."""
from archive import *
from astropy.wcs import WCS,FITSFixedWarning
import warnings
from scipy.ndimage import gaussian_filter,maximum_filter
from scipy.optimize import least_squares
warnings.simplefilter('ignore',FITSFixedWarning)
Y,X=np.mgrid[-9:10,-9:10]
def cut(r):
 p=image(r)
 with fits.open(p) as h:
  w=WCS(h["SCI"].header,h)
  xo,yo=np.rint(w.all_world2pix(h[0].header['RA_TARG'],h[0].header['DEC_TARG'],0)).astype(int)
  a=h["SCI"].data
  d=a[yo-31:yo+32,xo-31:xo+32]
  y,x=np.unravel_index(gaussian_filter(np.clip(d,-100,35000),2).argmax(),d.shape)
  x+=xo-31;y+=yo-31
  xy=np.array([[x,y],[x+1,y],[x,y+1]])
  sky=w.all_pix2world(xy,0)
  matrix=((sky[1:]-sky[0])*[np.cos(np.deg2rad(sky[0,1])),1]).T*3.6e6
  stamps=[a[y-9:y+10,x-9:x+10],h['DQ'].data[y-9:y+10,x-9:x+10],a[y+55-9:y+55+10,x-9:x+10]]
  return *stamps,matrix
def fit(a,ell=True):
 bg=np.median(a)
 z=a.astype(float)-bg
 f=gaussian_filter(z,.58)
 y,x=np.nonzero((maximum_filter(f,3)==f)&(X**2+Y**2<32)&(f>f.max()*.27))
 if len(y)<2:return np.full(7,np.nan)
 i,j=np.argsort(f[y,x])[-2:][::-1]
 y1,x1,y2,x2=y[i]-9,x[i]-9,y[j]-9,x[j]-9
 peak=f.max()
 def model(t):
  x1,y1,x2,y2,h,l,w,b,g,e,k=t
  def ps(x,y):
   u=X-x;v=Y-y
   return (1+((1+e)*u*u+(1-e)*v*v+2*k*u*v)/w**2)**(-b)
  return h*((1-l)*ps(x1,y1)+l*ps(x2,y2))+g
 ini=[x1,y1,x2,y2,peak*2.7,.47,1.3,2.5,0,0,0]
 lim=.23 if ell else 1.e-7
 lo=[x1-1.3,y1-1.3,x2-1.3,y2-1.3,.6*peak,.10,.54,1.25,-300,-lim,-lim]
 hi=[x1+1.3,y1+1.3,x2+1.3,y2+1.3,6*peak,.9,3.,8.,300,lim,lim]
 s=np.sqrt(np.maximum(z,0)+100+(.018*z)**2)
 opt=least_squares(lambda t:((model(t)-z)/s).ravel(),ini,bounds=(lo,hi),loss='soft_l1',f_scale=2,x_scale='jac')
 if not opt.success:raise RuntimeError(opt.message)
 x1,y1,x2,y2,h,l,w,b,g,e,k=opt.x
 d=np.hypot(x1-x2,y1-y2)
 return np.array([x2-x1,y2-y1,d,l,w,b,np.sqrt(opt.cost/z.size)])
def source():
 rows=roster()
 raw=[cut(r) for r in rows]
 a,flags,bg,matrix=map(np.array,zip(*raw))
 sha=np.array([hashlib.sha256(image(r).read_bytes()).hexdigest() for r in rows])
 return dict(a=a,flags=flags,bg=bg,cd=matrix,sha=sha,expected=np.loadtxt(C/'hst-pred.txt'))
def assess(t):
 out=[]
 for a,flags,m,v in zip(t['a'],t['flags'],t['cd'],t['expected']):
  sat=np.any(((flags & 256)>0)&(X*X+Y*Y<=30))
  if sat:out.append(np.r_[1,np.full(8,np.nan)]);continue
  r=fit(a);alt=fit(a,False)
  diff=m@r[:2]
  flip=diff@v<0
  l=r[3] if not flip else 1-r[3]
  s=alt[3] if (m@alt[:2])@v>0 else 1-alt[3]
  if flip:diff*=-1
  out.append(np.r_[0,r[2],l,s,diff,np.linalg.norm(diff-v),r[5:]])
 return np.array(out)
if __name__=='__main__':
 p=C/'hst.npz'
 if not p.exists():np.savez_compressed(p,**source())
 t=np.load(p);out=assess(t)
 for i,(r,o) in enumerate(zip(roster(),out)):
  print(i,r['band'],o.round(3))
 np.savetxt(C/'res.txt',out)

def inject(t,n=160):
 """Poisson realization of a core + diffuse halo with offsets, asymmetry, and real off-target backgrounds."""
 rng=np.random.default_rng(61714)
 frac=np.array([.35,.44,.50,.55])
 out=[]
 for i in range(n):
  f=frac[i%4]
  bg=t['bg'][rng.integers(len(t['bg']))].astype(float)
  ang=rng.uniform(0,2*np.pi);d=rng.uniform(3.,4.9)
  dx,dy=d*np.array([np.cos(ang),np.sin(ang)])
  x,y=rng.uniform(-.5,.5,2)
  wx,wy=rng.uniform(.63,.82,2)
  def light(u,v):
   r2=(X-u)**2+(Y-v)**2
   gauss=np.exp(-.5*(((X-u)/wx)**2+((Y-v)/wy)**2))
   halo=np.exp(-.5*r2/1.72**2)
   return .68*gauss/gauss.sum()+.32*halo/halo.sum()
  a=bg+rng.poisson(2e5*((1-f)*light(x-dx/2,y-dy/2)+f*light(x+dx/2,y+dy/2)))
  q=fit(a)
  ft=q[3] if q[0]*dx+q[1]*dy>0 else 1-q[3]
  out.append([d,f,q[2],ft])
 return np.array(out)
def summarize(t):
 out=assess(t);rec=inject(t)
 ok=(abs(rec[:,2]-rec[:,0])<.1*rec[:,0])&(abs(rec[:,1]-rec[:,3])<.04)
 print("Implants",ok.sum(),len(ok),np.nanpercentile(rec[:,3]-rec[:,1],[5,50,95]))
 v=np.array([a['root'][:6] for a in roster()])
 band=np.array([a['band'] for a in roster()])
 sel=out[:,1]>=3
 print('All, saturated, 2 peaks, accepted, accepted V:',len(out),int(out[:,0].sum()),np.isfinite(out[:,1]).sum(),sum(sel),sum(sel&(band=="F555W")))
 l=[];alt=[]
 for g in np.unique(v):
  ix=(v==g)&sel&(band=="F555W")
  if not ix.any():continue
  r=np.median(out[ix],axis=0)
  print(g,ix.sum(),np.round(r[2:7],4))
  l.append(r[2]);alt.append(r[3])
  assert r[6] < .10*np.linalg.norm(np.median(t['expected'][ix],axis=0))
 print('Hubble median fractions',np.median(l),np.median(alt),'range',min(l),max(l))
 return out,np.median(l)
