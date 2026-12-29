"""Sensitivity to actual dilution, timing asymmetry and alternative clocks."""
from common import *
from compare import differences, test, Data, series, forecast
from calibrate import FLOOR

def recalibrate(rows,fake):
 # Use actual per-event depth and off-eclipse changes in the target aperture.
 # No smaller error than the original control rule.
 from calibrate import recovery
 factors=[]
 for k in (0,1):
  v=fake[(fake[:,2]==k)&np.isfinite(fake[:,6])]
  factors.append([v[:,6].std(),np.sqrt(np.mean((v[:,6]/v[:,7])**2))])
 return np.array(factors)
def stress(rows,cal,fake):
 t=series(rows,cal)
 f=recalibrate(rows,fake)
 raw=np.array([r['err'] for r in rows if r['status']=='ok'])
 t.e=np.maximum(t.e,np.maximum(f[t.k,0],f[t.k,1]*raw))
 return t
def resample(K,T,P,fake):
 # Reuse entire translated windows within season. Require at least one
 # usable event of BOTH types. Treat the resulting templates as a finite
 # sensitivity experiment, not 16384 independent observations.
 from compare import fit
 D=differences(K,T,P)
 rng=np.random.default_rng(76002)
 shifts=np.unique(fake[:,4])
 error=[]
 for sec in D[:,0]:
  m=T.group==sec
  a=fake[(fake[:,1]==sec)&np.isfinite(fake[:,6])]
  vals=[]
  for i in shifts:
   b=a[a[:,4]==i]
   by={(int(k),int(c)):v for k,c,_,_,v in b[:,2:7]}
   errs=np.array([by.get((k,c),np.nan) for k,c in zip(T.k,T.c)])
   w=m*np.isfinite(errs)/T.e**2
   if any(not w[T.k==j].sum() for j in (0,1)):continue
   vals.append(sum((2*j-1)*np.nansum(errs*w*(T.k==j))/w[T.k==j].sum() for j in [0,1]))
  error.append(np.array(vals))
 draws=np.array([rng.choice(v,16384)+rng.normal(0.,25.,16384) for v in error]).T
 e,y,g,f=D.T[4:]
 d=f-g
 info=sum((d/e)**2)
 out=[]
 for m in (0.,1.):
  q=draws+m*d
  scale=q@(d/e**2)/info
  z=(2*q*d-d*d)/e**2
  gain=z.sum(1)
  out.append([np.mean(scale),np.std(scale),sum((gain>=9)&(gain-z.max(1)>0)&(scale*np.sqrt(info)>=3)),sum(scale>=test(D)[5])])
 return np.array(out),np.array([[len(v),np.mean(v),np.std(v)] for v in error])
def rivals(K,T,P):
 X,y,e,g,b=curvature(K,T,P,return_data=True)
 x=X[:,2]
 def score(X):
  w=e
  for _ in range(12):
   b=fit(X,y,w)
   z=(y-X@b)/e
   w=e*(1+(z/2.5)**2)**.25
  return np.sum(12.5*(np.sqrt(1+(z/2.5)**2)-1)),b[-1]
 def add(col):return score(np.column_stack([X[:,:-1],col]))
 # Linear change, single mission jump, a change of binary period, parabola.
 steps=np.array([[t,*add(np.maximum(0,x-t))] for t in np.arange(x[g<100].max(),x[g>=100].min(),.02)])
 return score(X[:,:-1]),add(g>=100),steps[steps[:,1].argmin()],score(X)
def perturbations(n):
 from orbits import STAR,predictions
 # One-parameter changes, no access to the joint discovery posterior.
 delta={34:(.081,.007,.021,2.5),35:(.105,.011,.021,2.7)}[n]
 for j in range(4):
  for sign in [-1,1]:
   p=list(STAR[n].outer)
   p[j]+=sign*delta[j]
   yield predictions(n,outer=p)
 for m in [.8,1.2]:yield predictions(n,mult=m)
def pulsations(K,P):
 # Can an arbitrary constant apsidal rate match the short oscillations?
 # Remove affine terms independently for each eclipse sequence.
 X=K.design()
 A=np.column_stack([X,K.k*X[:,2]])
 y=K.y-K.pull(P[1])
 v=K.pull(P[2]-P[1])
 def solve(t):
  a=A[t];b=np.column_stack([a,v[t]])
  def stat(x):return np.sum(((y[t]-x@fit(x,y[t],K.e[t]))/K.e[t])**2)
  z=np.linalg.lstsq(b/K.e[t,None],y[t]/K.e[t],rcond=None)[0]
  return np.array([stat(a),stat(b),z[-1],np.linalg.inv((b/K.e[t,None]).T@(b/K.e[t,None]))[-1,-1]**.5])
 q=solve(np.ones(len(y),bool))
 drops=np.array([solve(K.group!=g) for g in np.unique(K.group)])
 return np.r_[q,drops[:,2].std()*np.sqrt(len(drops)-1),np.min(drops[:,0]-drops[:,1])]
def classical(n,k2=.01,vsini=5.):
 from orbits import STAR,G,RS,C
 s=STAR[n]
 p,es,ec,*_=s.binary
 a=(G*sum(s.m)*(p/(2*np.pi))**2)**(1/3)
 e2=es**2+ec**2
 f=(1-e2)**-2
 g=(1+1.5*e2+.125*e2*e2)/(1-e2)**5
 gr=3*G*sum(s.m)/(a*C**2*(1-e2))
 td=rot=0.
 for i in [0,1]:
  r=RS*s.r[i];q=s.m[1-i]/s.m[i]
  spin=vsini*86400/149597870.7/(2*np.pi*r/p)
  td+=k2*(r/a)**5*15*q*g
  rot+=k2*(r/a)**5*(1+q)*f*spin**2
 return np.array([td/gr,rot/gr,gr])
