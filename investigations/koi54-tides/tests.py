"""Retained design tests and multi-day noise calibration for KOI-54."""
import numpy as np
from measure import F, P, DIF, metrics, wrap, fit, se, wave, subtract

SETS=[(0,3),(3,5),(5,7),(7,9),(9,11),(11,13),(13,15),(15,18)]
ANCHOR=591.4
BASE=.02620
def forecasts(t):
 return np.array([BASE,BASE+DIF*(t-ANCHOR),.0094269668+2.8938132e-5*t])

def simulation(d,kres,M=128):
 # Fit an arbitrary initial phase on exact-harmonic or freely slipping tides.
 # Residuals are sign-randomized in blocks. The first epoch is a real Kepler
 # trace with off-grid modes. Use it at the TESS dates with random offsets.
 est,t,g,x,y,c,r,ok,dt=fit(d,details=True)
 rng=np.random.default_rng(38118+int(g[0]))
 labels=np.unique(np.column_stack([g,np.floor((t-t[0])/5)]),axis=0,return_inverse=True)[1]
 beta=np.linalg.pinv(x[ok])[:4]
 proj=beta
 tK,resK=kres
 p0,p1=forecasts(t[ok].mean())[:2]
 # Correlated background at the observed times, plus extra Kepler variability.
 amp=est[:2]
 jumps=rng.uniform(tK.min(),tK.max()-np.ptp(t),M)
 extra_trace=np.stack([np.interp(t-t.min()+j,tK,resK) for j in jumps],axis=1)
 noise=r[:,None]*rng.choice([-1.,1.],(labels.max()+1,M))[labels]+extra_trace
 noise=subtract(t,g,noise)
 # Left inverse on the same joint sine/cosine and nuisance model.
 noisefit=(proj@noise[ok]).T
 phase=rng.uniform(-.5,.5,M)
 out=[]
 for case,slip in enumerate([0.,DIF]):
  arg=phase[:,None]+np.array([0.,BASE-slip*ANCHOR])
  z=amp[None,:]*np.exp(2j*np.pi*arg)
  design=wave(t,dt,F+[0.,slip])
  signal=subtract(t,g,design)
  trial=noisefit+(np.stack([z.real,z.imag],-1).reshape(M,4)@(proj@signal[ok]).T)
  recovered=np.array([metrics(b) for b in trial])
  diff=recovered[:,4]
  prefer=abs(wrap(diff-p1))<abs(wrap(diff-p0))
  out.append([int(prefer.sum()),np.mean(wrap(diff-[p0,p1][case])),np.sqrt(np.mean(wrap(diff-[p0,p1][case])**2)),*np.std(recovered[:,[0,1,5]],axis=0)])
 return np.array(out)

def alternatives(d):
 est=fit(d)
 out=[]
 for kw in [{'raw':True},{'cut':.06},{'cut':.10},{'chunk':3.},{'chunk':8.},{'deg':3},{'extra':[]},
  *[{'period':p,'f':np.array([90.,91.])/p} for p in (P-.0003,P+.0003)]]:
  a=fit(d,**kw)
  a[2:5]=est[2:5]+wrap(a[2:5]-est[2:5])
  out.append(a)
 return np.array(out)
def envelope(d):
 est=fit(d)
 stat=np.max([se(d,days=k) for k in (3,5,7)],axis=0)
 diff=np.abs(alternatives(d)-est)
 return est,stat,diff.max(0)
