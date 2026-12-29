from extras import *
from model import *
def ep(t):
 epochs=np.rint((t+2457000-2443158.705)/19.2654)
 for E in np.unique(epochs):
  for phase in [0,.36]:
   t0=2443158.705+(E+phase)*19.2654-2457000
   k=abs(t-t0)<.9
   if k.sum()>20 and np.ptp(t[k])>1.1:
    yield int(E),int(phase>0),t0,k
def centre(t,y,t0,f=F):
 u=t-t0
 v=np.arange(-.1,.52,.002)
 B=np.vander(u,6)
 W=wave(t,f,3)
 X=np.c_[B,W]
 beta=ls(X,y)
 return v[np.argmin(np.vander(v,6)@beta[:6])]
def val(d,f=F):
 w=d[:,1]+1j*d[:,2]
 b=[]
 for i in np.unique(d[:,-1]):
  k=d[:,-1]==i
  b.append(np.mean(w[k]))
 return np.array(b)
def amp(t,y,t0,w=.375,order=4,h=3):
 k=abs(t-t0)<w
 if k.sum()<22 or np.ptp(t[k])<w*1.55:return
 X=design(t[k],F,h,order)
 b=ls(X,y[k])[order+1:]
 return b[:h]+1j*b[h:]
def check(x,w=.375,order=4,cen=.20,ap=2):
 spec=[]
 for s in np.unique(x[:,1]):
  t,y=x[x[:,1]==s][:,[0,ap]].T
  o=away(t)
  d=part(t[o],y[o],F)
  good=d[:,3]<.15*np.median(abs(d[:,1]+1j*d[:,2]))
  c=np.mean(d[good,1]+1j*d[good,2])
  for j,l,t0,k in ep(t):
   u=centre(t[k],y[k],t0)
   tau=t0+(cen if cen is not None else u)
   a=amp(t,y,tau,w,order)
   if a is None:continue
   spec.append([s,j,l,u,abs(a[0])/abs(c),np.real(a[0]/c),np.angle(a[0]/c)*3472,abs(a[1])/abs(c)])
 return np.array(spec)
