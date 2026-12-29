from pulse import timing,harmonics,center,stats,fit,jack,amp,vectors,projection,DAY
import numpy as np
def blockprep(d,width=300,c=2,lum=None,omit=0):
 t,g,y=d[:,0],d[:,1],d[:,c]
 _,g=np.unique(g,return_inverse=True)
 b=np.zeros(len(y),int)
 for j in np.unique(g):
  k=g==j
  dur=(t[k][-1]-t[k][0])*DAY+2.58
  b[k]=10000*j+np.floor(np.arange(k.sum())*max(1,round(dur/width))/k.sum()).astype(int)
 b=np.unique(b,return_inverse=True)[1]
 h=harmonics(timing(t));r=center(t,b,y);x=center(t,b,h)
 def mean(u):return np.bincount(b,u)/np.bincount(b)
 def residual_means(v):
  s=stats(x,center(t,b,v),b)
  a=fit(s)[0]
  # per-bin pulse-free central level
  return mean(v-(h*a[b]).sum(1))
 total=residual_means(y)
 f=total if lum is None else residual_means(d[:,lum])
 return t,g,b,x,r,f[b],total[b]
def calc(d,width=300,c=2,lum=None,kind='base',dt=0,par=0, verbose=False):
 t,g,b,x,r,f,l=blockprep(d,width,c,lum)
 m=lambda b,f:np.bincount(b,f)[b]/np.bincount(b)[b]
 if kind=='point':f=m(g,f)
 if kind=='within':f=f-m(g,f)
 if kind=='flare':
  k=l<np.percentile(l,90);x=x[k];f=f[k];r=r[k];t=t[k];g=np.unique(g[k],return_inverse=True)[1];l=l[k];b=np.unique(b[k],return_inverse=True)[1]
 a0=fit(stats(x,r,g).sum(0))[0]
 z=f-f.mean()
 mat=np.c_[x,x*z[:,None]]
 if kind=='within':
  s=stats(mat,r,g); T=s[:,4:,4:]-s[:,4:,:4]@np.linalg.solve(s[:,:4,:4],s[:,:4,4:])
  coef=np.r_[a0,fit(T.sum(0))[0]]
  jk=np.c_[np.tile(a0,(len(T),1)),fit(T.sum(0)-T)[0]]
 else:
  s=stats(mat,r,g)
  coef=fit(s.sum(0))[0]; jk=fit(s.sum(0)-s)[0]
 u=vectors(a0)
 def result(A):
  a=projection(A[...,:4],u);alpha=projection(A[...,4:],u)
  r=a[...,0]/(4*a[...,1])
  slope=alpha[...,0]*r-alpha[...,1]*r*r
  denom=1-alpha[...,1]-slope
  return np.concatenate([alpha,projection(A[...,4:],u[:,::-1]*[-1,1]),((alpha[...,0]+2*alpha[...,1]+slope)/denom)[...,None],((-alpha[...,0]+2*alpha[...,1]+slope)/denom)[...,None]],axis=-1)
 q=result(coef);js=result(jk)
 if verbose:print('frac',amp(a0)/np.mean(l),'a',a0,'point frac',np.bincount(g,z*z)/np.sum(z*z),'jk1',js[:,0])
 return q,jack(js)
def wild(d,w=300,c=2):
 t,g,b,x,r,f,l=blockprep(d,w,c)
 z=f-f.mean()
 X=np.c_[x,x*z[:,None]]
 s=stats(X,r,g)
 total=s.sum(0)
 H=total[:8,:8]
 coef=fit(total)[0]
 u=vectors(coef[:4])
 flip=(1-2*((np.arange(2**len(s))[:,None]>>np.arange(len(s)))&1))
 # restricted under no 33s response only, leave 16.5s free. Alternate: no response at either frequency.
 out=[]
 for fixed in [[4,5],[6,7],[4,5,6,7]]:
  ix=np.setdiff1d(np.arange(8),fixed)
  a=np.zeros(8);a[ix]=fit(total[np.ix_(np.r_[ix,8],np.r_[ix,8])])[0]
  inc=s[:,:8,-1]-s[:,:8,:8]@a
  samples=projection((a+flip@inc@np.linalg.inv(H))[:,4:],u)
  obs=projection(coef[4:],u)
  out.append(((np.abs(samples)>=np.abs(obs)-1e-10).mean(0),samples.std(0)))
 return np.array(out),samples
def nearby(d,w=300,c=2):
 t,g,b,x,r,f,l=blockprep(d,w,c)
 z=f-f.mean()
 X=np.c_[x,x*z[:,None]]
 a=np.linalg.lstsq(X,r,rcond=None)[0]
 # remove carrier with constant amplitude, preserve the light curve's flickering and any real growth
 y=r-x@a[:4]
 h=vectors(a[:4])
 samples=[]
 # Fourier frequencies 0.003–0.012 Hz away in 1/visit-length elements
 for df in np.r_[-np.arange(.003,.012,.0001),np.arange(.003,.012,.0001)]:
  ang=2*np.pi*((t-t[0])*DAY*df)
  C=np.cos(ang); S=np.sin(ang)
  A=2*np.pi*timing(t)
  B=np.column_stack([v(a+ang) for a in (A,2*A) for v in (np.cos,np.sin)])
  res=center(t,b,B)
  cf=np.linalg.lstsq(np.c_[res,z[:,None]*res],y,rcond=None)[0][4:]
  samples.append(projection(cf,h))
 return projection(a[4:],h),np.array(samples)
