"""AE Aquarii, paired FOS light. All regressions are linear in the signed quadratures."""
from pulse import timing,harmonics,center,stats,fit,jack,amp,vectors,projection,DAY
import numpy as np

def years(d):
 return [d[d[:,1]<8],d[d[:,1]>=8]]

def blockprep(d,width=300,c=2):
 t,g,y=d[:,0],d[:,1],d[:,c]
 _,g=np.unique(g,return_inverse=True)
 b=np.zeros(len(y),int)
 for j in np.unique(g):
  k=g==j
  dur=(t[k][-1]-t[k][0])*DAY+2.58
  b[k]=10000*j+np.floor(np.arange(k.sum())*max(1,round(dur/width))/k.sum()).astype(int)
 b=np.unique(b,return_inverse=True)[1]
 h=harmonics(timing(t));r=center(t,b,y);x=center(t,b,h)
 # Remove both free sinusoids before estimating each local mean.
 a=fit(stats(x,r,b))[0]
 f=np.bincount(b,y-(h*a[b]).sum(1))/np.bincount(b)
 return t,g,b,x,r,f[b]

def design(d,width=300,ind=False,within=False,mask=None,orbits=False):
 t,g,b,x,r,f=blockprep(d,width)
 *_,ro,fo=blockprep(d,width,-1)
 if mask is not None:
  # Remove complete time bins. No trends or flux levels span the boundary.
  if mask=='top':keep=f<np.percentile(f,90)
  elif mask=='spikes':keep=(np.bincount(b,abs(r)>1.5)==0)[b]
  else:raise ValueError(mask)
  t,g,b,x,r,f,ro,fo=[v[keep] for v in (t,g,b,x,r,f,ro,fo)]
 if orbits:g=np.cumsum(np.r_[False,np.diff(t)*DAY>2000])
 g=np.unique(g,return_inverse=True)[1]
 xf=fo if ind else f
 def ag(a):return np.bincount(g,a)[g]/np.bincount(g)[g] if within else np.mean(a)
 z=xf-ag(xf)
 scale=np.dot(z,fo-ag(fo))/np.dot(z,f-ag(f))
 z=z*np.dot(z,f-ag(f))/np.dot(z,z)
 X=np.c_[x,x*z[:,None]]
 # Recompute intensity conversion when leaving out each sequence.
 rel=[1.]
 for j in np.unique(g):
  k=g!=j
  if within:zz=z[k];a=(fo-ag(fo))[k];bb=(f-ag(f))[k]
  else:zz=z[k]-z[k].mean();a=fo[k];bb=f[k]
  rel.append(np.dot(zz,a)/np.dot(zz,bb)/scale)
 return t,g,b,X,r,ro/scale,z,scale,np.array(rel),f,fo

def restrict(C,phase):
 # Under equal in-phase response, leave the other 7 coefficients free.
 H=C.sum(0)
 mat=H[:-1,:-1]
 signs=1-2*((np.arange(2**len(C))[:,None]>>np.arange(len(C)))&1)
 scores=[]
 for j in range(2):
  row=np.r_[np.zeros(len(mat)-4+2*j),phase[j],np.zeros(2-2*j)]
  direction=np.linalg.solve(mat,row)
  h=fit(H)[0]
  restricted=h-direction*(h@row)/(direction@row)
  sc=(C[:,:-1,-1]-C[:,:-1,:-1]@restricted)@direction
  scores.append(signs@sc)
 return np.array(scores).T

def paired(d,rotate=False,within=False,**kw):
 t,g,b,X,r,v,z,scale,rel,f,fo=design(d,within=within,**kw)
 def normal(y):
  G=stats(X,y,g)
  if not within:return G
  # Profile four independent pulse intercepts per pointing.
  return G[:,4:,4:]-G[:,4:,:4]@np.linalg.solve(G[:,:4,:4],G[:,:4,4:])
 def solve(s):
  ss=s.sum(0);return np.vstack([fit(ss)[0],fit(ss-s)[0]])
 def regression(y):
  h=solve(normal(y))
  if within:h=np.c_[solve(stats(X[:,:4],y,g)),h]
  return h
 u,w=regression(r),regression(v)
 # The direction is estimated afresh on each deletion.
 phase=np.array([vectors(a) for a in u[:,:4]])
 phase2=np.array([vectors(a) for a in w[:,:4]]) if rotate else phase
 su=projection(u[:,4:],phase);sv=projection(w[:,4:],phase2)/rel[:,None]
 ratio=projection(w[:,:4],phase)/(projection(u[:,:4],phase)*rel[:,None])
 diff=su-sv
 draws=restrict(normal(r-v),phase[0])
 result=np.column_stack([su,sv,diff,sv-su*ratio])
 if not rotate:np.testing.assert_allclose(draws[0],diff[0],atol=1e-10)
 return dict(coef=result[0],deletions=result[1:],error=jack(result[1:]),flips=draws,
 carrier=np.array([amp(u[0,:4]),scale*amp(w[0,:4])]),
 carrier_error=np.array([jack(amp(u[1:,:4])),scale*jack(amp(w[1:,:4]))]),
 light=np.array([f.mean(),fo.mean()]),ratio=ratio[0],scale=scale,
 cross=projection(u[0,4:]-w[0,4:],phase[0,:,::-1]*[-1,1]),
 leverage=np.bincount(g,z*z)/np.dot(z,z),bins=len(np.unique(b)),r=np.corrcoef(f,fo)[0,1])
def pooled(d,**kw):
 a,b=[paired(v,**kw) for v in years(d)]
 out=dict(years=[a,b],coef=(a['coef']+b['coef'])/2,error=np.hypot(a['error'],b['error'])/2)
 if not kw.get("rotate",False):
  ss=((a['flips'][:,None]+b['flips'][None])/2).reshape(-1,2)
  n=np.sum(abs(ss)>=abs(ss[0])-1e-10,axis=0)
  p=n/len(ss)
  out.update(n=n,nflip=len(ss),p=p,restricted=ss.std(0),holm=np.maximum(p,2*p.min()).clip(max=1))
 return out

def near(d,grid):
 """At neighboring clocks, test the same paired slope along the real spin direction."""
 t,g,b,X,u,v,z,scale,_,f,fo=design(d)
 h=fit(stats(X,u,g).sum(0))[0][:4]
 carrier=fit(stats(X,u-v,g).sum(0))[0][:4]
 y=u-v-X[:,:4]@carrier
 phase=vectors(h)
 cols=[]
 a=2*np.pi*(timing(t)%1)
 for df in grid:
  angle=(t-t[0])*DAY*(2*np.pi*df)
  w=center(t,b,np.column_stack([op(arg+angle) for arg in (a,2*a) for op in (np.cos,np.sin)]))
  w=np.c_[w,w*z[:,None]]
  cols.append(projection(np.linalg.solve(w.T@w,w.T@y)[4:],phase))
 return np.array(cols)

def phase_trials(d,n,rng,amplitudes):
 """Rotate the paired residuals in phase, together within each HST orbit.
 
 The random phase applies to the flicker, with the 2:1 relation preserved.
 Inject slopes independently of the fitted interaction. Keep real means and sampling.
 """
 t,g,b,X,u,v,z,scale,_,f,fo=design(d,orbits=True)
 r=np.c_[u,v]
 H=X.T@X
 co=np.linalg.solve(H,X.T@r)
 direction=vectors(co[:4,0])
 # Remove only a stationary spin wave, so the noise still includes actual pulse changes.
 resid=r-X[:,:4]@co[:4]
 # X in each orbit times a constant harmonic rotation is a phase-shifted design.
 scores=np.array([X[g==i].T@resid[g==i] for i in np.unique(g)])
 theta=rng.uniform(-np.pi,np.pi,(n,len(scores),1))*[1,2,1,2]
 c,s=np.cos(theta),np.sin(theta)
 Z=scores.reshape(len(scores),4,2,2)
 scatter=np.empty((n,4,2,2))
 scatter[:,:,0]=np.einsum('nij,ijk->njk',c,Z[:,:,0])-np.einsum('nij,ijk->njk',s,Z[:,:,1])
 scatter[:,:,1]=np.einsum('nij,ijk->njk',s,Z[:,:,0])+np.einsum('nij,ijk->njk',c,Z[:,:,1])
 # Projection onto the actual, unrotated design. This is a score perturbation,
 # not a fresh photometric extraction or a permutation of independent samples.
 noise=np.linalg.solve(H,scatter.reshape(n,8,2))
 # A slight lag and finite integration for a 33 s / 16.5 s signal.
 lag=2*np.pi*np.array([1,2])*.6/33.0768
 basis=(direction*np.cos(lag[:,None])+direction[:,::-1]*[-1,1]*np.sin(lag[:,None]))*np.sinc(np.arange(1,3)*2.48/33.0768)[:,None]
 # Flare and pulse spectrum models both include red noise from both channels.
 out=[]
 for a,beta in amplitudes:
  trial=noise.copy()
  trial[:,:4]+=co[:4]
  trial[:,4:]+=basis.reshape(1,4,1)*np.array([a,beta])
  uv=trial[:,:4,0].reshape(n,2,2)
  vec=uv/np.linalg.norm(uv,axis=-1,keepdims=True)
  out.append(projection(trial[:,4:,0]-trial[:,4:,1],vec))
 return np.array(out)

def controls(d,n=8192):
 rng=np.random.default_rng(470071)
 grid=np.r_[-np.arange(30,120),np.arange(30,120)]*.0001
 close=np.mean([near(a,grid) for a in years(d)],axis=0)
 inj=[(0,0),(.025,.025),(.01,0),(.02,0),(.03,0)]
 sims=np.mean([phase_trials(a,n,rng,inj) for a in years(d)],axis=0)
 return close,sims

def highlow(d):
 t,g,b,X,u,v,z,scale,_,f,fo=design(d)
 q=fit(stats(X,u,g).sum(0))[0]
 phase=vectors(q[:4])
 out=[]
 for a in (f<=np.median(f),f>=np.quantile(f,.9)):
  nu=fit(stats(X[a,:4],u[a],g[a]).sum(0))[0]
  nv=fit(stats(X[a,:4],v[a]*scale,g[a]).sum(0))[0]
  out.append(np.r_[f[a].mean(),fo[a].mean(),projection(nu,phase),projection(nv,phase)])
 return np.array(out)
