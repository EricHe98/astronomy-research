from blocks import *

def cut(x,phase,width):
 # Remove any interval overlapping the nominated window.
 n=cycles(x[:,0],53531.8,41.478,-1.98)
 return abs((n-phase+.5)%1-.5)>width+x[:,3]/(2*41.48)

def leverage(v,p):
 z=jacobian(v.resid,p,[.0005,.000005,.001])
 g=z[:,-1]-z[:,:2]@np.linalg.lstsq(z[:,:2],z[:,-1],rcond=None)[0]
 return g@g

def recut(x):
 v=level(x)
 p,c=v.fit()
 base=leverage(v,p)
 for phase in (-.04,0.):
  for width in (.015,.035,.05,.08,.12):
   a=level(x[cut(x,phase,width)])
   q,cost=a.fit()
   yield phase,width,len(a.t),leverage(a,p)/base,q[-1],covariance(a,q)[0][-1],a.fit(D=-3.7)[1]-cost,a.fit(D=0)[1]-cost

def flexible(v,h=5,split=False,D=None):
 # Replace the Kepler velocity with an arbitrary band-limited periodic waveform.
 from flares import waves
 def make(z):
  return [53531.65,41.477+.001*z[0],z[1] if D is None else D]
 # First-order removal of the monitor correction with the actual local mean spin.
 obs=v.project(v.y/(1+v.v0))
 def design(z):
  w=waves(cycles(v.t,*make(z)),h)
  a=np.sinc(v.span[:,None]*np.arange(1,h+1)/41.48)
  m=w*np.c_[a,a]*v.freq[:,None]/1460.
  if split:m=np.c_[m*(v.src==0)[:,None],m*(v.src==1)[:,None]]
  return np.array([v.project(c) for c in m.T]).T
 def fn(z):
  X=design(z)
  return obs-X@np.linalg.lstsq(X,obs,rcond=None)[0]
 r=least_squares(fn,[0.,-1.7] if D is None else [0.],jac=lambda z:jacobian(fn,z,[.001]*len(z)),ftol=1.e-8)
 assert r.success
 X=design(r.x)
 b=np.linalg.lstsq(X,obs,rcond=None)[0]
 Z=jacobian(lambda z:obs-design(z)@b,r.x,[.001]*len(r.x))
 se=cluster(r.fun,np.c_[Z,-X],group(v.base,166)[v.idx])[0][:len(r.x)]
 return make(r.x),se,r.fun@r.fun
