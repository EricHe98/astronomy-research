from model import *
from extras import scrub
def delaydata(x,ap=2,span=2,mask=1,order=3,f=F,h=3):
 d=clocks(scrub(x),ap,span,mask,f,h,order)
 t,a,b,e,c,q,s=d.T
 w=a+1j*b
 # Conditioning on a per-sector amplitude scale. Exclude only grossly noisy phase measurements.
 med=np.array([np.median(abs(w[s==j])) for j in s])
 ok=e<med*.15
 ref=np.array([np.mean(w[(campaign(s)==j)&ok]) for j in campaign(s)])
 lag=np.angle(w/ref)*86400/(TAU*f)
 se=e/med*86400/(TAU*f)
 return np.c_[t,s,lag,se,abs(w),forward(t),ok]
def timing(z,how='common',dt=0,floor=180,full=False):
 t,s,y,err,amp,A,C,ok=z[z[:,-1]==1].T
 C=forward(t,dt)[:,1]
 g=campaign(s)
 era=(g[:,None]==np.unique(g))
 B=np.c_[era,t-t.mean()] if how=='common' else np.c_[era,era*(t-t.mean())[:,None]]
 sig=np.hypot(floor,err)
 q=np.linalg.qr(B/sig[:,None])[0]
 def res(v):
  r=v/sig
  return r-q@(q.T@r)
 d=np.c_[res(A),res(C)]
 spans=d@np.array([[1,-169/181,0,0,0,0,0,0],[0,0,1,-1,-2,-3,-4,-5]])
 l=res(y)
 r=d.T@l/(d**2).sum(axis=0)
 sd=np.sqrt(np.sum((l[:,None]-d*r)**2,axis=0)/(len(t)-B.shape[1]-1)/(d**2).sum(axis=0))
 gain=2*l@spans-(spans**2).sum(axis=0)
 if not full:return np.r_[len(l),r[0],sd[0],r[1],sd[1],l@l,gain[:5]]
 return t,s,y,sig,B,q,d,spans,l

def scrambled(z,n=10000,seed=5980,how='common',size=2,floor=180):
 t,s,y,sig,B,Q,d,X,l=timing(z,how=how,floor=floor,full=True)
 obs=2*l@X-(X**2).sum(axis=0)
 rng=np.random.default_rng(seed)
 L=np.empty((n,len(t)))
 g=campaign(s)
 for j in np.unique(g):
  k=np.where(g==j)[0];a=len(k);b=-(-a//size)
  V=np.argsort(rng.random((n,b)),axis=1)
  ii=(size*V[:,:,None]+np.arange(size)).reshape(n,-1)
  ii=ii[ii<a].reshape(n,-1)
  # random block boundary
  L[:,k]=l[k[(ii+rng.integers(a,size=(n,1)))%a]]
 gains=2*L@X-(X**2).sum(axis=0)
 recovery=[]
 for axis in range(X.shape[1]):
  gain=gains+2*X[:,axis]@X
  recovery.append([np.mean(gain.argmax(axis=1)==axis),np.mean((gain.argmax(axis=1)==axis)&(gain[:,axis]>np.quantile(gains.max(axis=1),.99)))])
 return obs,np.sum(gains.max(axis=1)>=obs[0]),np.quantile(gains.max(axis=1),[.95,.99]),np.array(recovery)
