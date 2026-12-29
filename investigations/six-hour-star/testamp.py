from model import *
from extras import scrub
from trial import ep,amp
def table(x,ap=2,width=.375,order=4,center=.25):
 result=[]
 for s in np.unique(x[:,1]):
  t,y=x[x[:,1]==s][:,[0,ap]].T
  m=away(t)
  arr=part(t[m],y[m],F)
  v=arr[:,1]+1j*arr[:,2];v2=arr[:,4]+1j*arr[:,5]
  good=arr[:,3]<.15*np.median(abs(v))
  c=v[good].mean();c2=v2[good].mean()
  for E,l,t0,k in ep(t):
   T=t0+center
   a=amp(t,y,T,w=width,order=order)
   if a is None:continue
   depth=np.median(y[m])-np.median(y[abs(t-T)<.16])
   z=a[0]/c
   # pulsation phase at center
   phase=(F*T-np.angle(c)/TAU)%1
   result.append([s,E,l,T,depth,np.median(y[m]),abs(c),abs(z),z.real,z.imag,phase,abs(a[1]/c2),(a[1]/c2).real,np.angle(z)*86400/(TAU*F)])
 return np.array(result)
def leakage(d):
 for kind in [0,1]:
  D=d[d[:,2]==kind]
  z=D[:,8]+1j*D[:,9]
  v=np.exp(1j*TAU*D[:,10])*D[:,4]/D[:,6]
  u=np.c_[np.ones(len(z)),v]
  a=ls(u,z)
  print(kind,'z, rms and max coherent leakage',a.round(4),np.std(z-u@a).round(3),np.mean(abs(v*a[1])).round(3),'if unchanged',np.std(z-v*ls(v[:,None],z-1)[0]).round(3))
