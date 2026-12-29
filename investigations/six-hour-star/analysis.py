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
