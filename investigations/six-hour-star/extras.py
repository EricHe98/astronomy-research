from model import *
from scipy.ndimage import median_filter
def scrub(x):
 # Exclude severe isolated jumps, mainly early-sector pointing excursions.
 m=np.ones(len(x),bool)
 for s in np.unique(x[:,1]):
  k=x[:,1]==s
  y=x[k,2]
  m[k]=np.abs(y-median_filter(y,5,mode="nearest")) < .025*np.median(y)
 return x[m]
def eclipse(x,ap=2,width=.5,order=3):
 for i in np.unique(x[:,1]):
  k=x[:,1]==i
  t,y=x[k][:,[0,ap]].T
  d=clocks(x[k],ap)
  c=np.median(d[:,1]+1j*d[:,2])
  print(i,'ref',round(abs(c),2),round(np.angle(c),2))
  for epoch in np.unique(np.rint((t+2457000-2443158.705)/19.2654)):
   t0=2443158.705+epoch*19.2654-2457000
   for lab,a in [('1',.012),('2',.372)]:
    k=abs(t-(t0+a*19.2654))<width
    if k.sum()>25 and np.ptp(t[k])>width*1.6:
     X=design(t[k],F,3,order)
     b=ls(X,y[k]);r=y[k]-X@b
     A=(b[order+1]+1j*b[order+4])/c
     print(lab,'ratio,lag,rms',round(abs(A),2),round(np.angle(A)*3472,1),round(np.std(r),2), '2f', round(np.hypot(b[order+2],b[order+5]),2))

def broad(x):
 from astropy.timeseries import BoxLeastSquares
 t,s,y=x[:,:3].T
 u=y.copy();v=y.copy();w=np.zeros_like(t)
 for sec in np.unique(s):
  k=s==sec
  u[k]=y[k]/np.median(y[k])-1
  dt=np.median(np.diff(t[k]))
  v[k]=u[k]-median_filter(u[k],int(.72/dt)//2*2+1)
  w[k]=dt**-.5
 r=BoxLeastSquares(t,u,w).power(np.linspace(10,30,18001),.9,oversample=5)
 print('Single box',r.period[r.power.argmax()])
 for p in [r.period[r.power.argmax()],19.2654]:
  k=np.floor(t/p%1*40).astype(int)
  print('minima',np.argsort(np.bincount(k,u/w**2)/np.bincount(k,1/w**2))[:5])
 k=abs(v)<.022
 print('Fast peak vs local')
 from scipy.signal import find_peaks
 f,q=LombScargle(t[k],v[k],w[k]).autopower(minimum_frequency=2,maximum_frequency=8,samples_per_peak=10)
 i=find_peaks(q)[0];j=i[np.argsort(-q[i])[:8]]
 print(np.c_[f[j],1/f[j],q[j]])
