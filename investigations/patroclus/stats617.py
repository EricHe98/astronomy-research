"""Block resampling and fixed-reference forecasts for an unresolved pair."""
from dynamics import *
from archive import C
import pandas as pd

L=.444
def tangent(z): return z[['d'+str(i) for i in range(6)]].values
def groups(t): return (np.diff(t,prepend=t[0])>1).cumsum()
def response(x,l,w):
 """Photocentre at infinity, otherwise maximize the sum of matched Gaussian line profiles."""
 if np.isinf(w):return np.broadcast_to(l,np.broadcast(x,l).shape)
 # For |x| < 2w only one maximum. Outside, follow the higher one.
 r=np.array(l)
 for i in range(50):
  r=1/(1+(1/l-1)*np.exp((.5-r)*(x/w)**2))
 return r
def trial(t,x,D,ctrl,draws=8192):
 """Draw complete comparison nights, not individual Gaia CCDs."""
 g=groups(t)
 pieces=[]
 for n,c in ctrl.groupby("mp"):
  for _,u in c.groupby(groups(c.jd.values)):
   pieces.append(u.res.values)
 rng=np.random.default_rng(617)
 val=np.array([np.resize(r,4) for r in pieces])
 vec=rng.integers(len(pieces),size=(draws,g.max()+1))
 assert max(np.bincount(g))<=4
 y=val[vec[:,g],np.array([sum(g[:j]==k) for j,k in enumerate(g)])]
 v=vanish(D,x)
 row=groups(t)
 bias=y@v/(v@v)
 print("Blocks",len(val),"trials",draws,"leverage",np.linalg.norm(v),"noise slope 2.5/50/97.5",np.quantile(bias,[.025,.50,.975]))
 # Common offset in unknown bandpass, plus light variation, plus scan-dependent phase/shape noise.
 l=np.clip(L+rng.normal(0,.014,(draws,1))+rng.normal(0,.019,vec.shape)[:,g],.36,.54)
 err=rng.normal(0,1.5,vec.shape)[:,g]
 for width in [np.inf,90.,55.,45.]:
  # Construct both hypotheses on the same draws. No knowledge of simulated labels in the fit.
  raw=(y+err+response(x,l,width)*x)@v/(v@v)
  label=rng.integers(2,size=draws);b=np.where(label==0,LOW,EQUAL)
  rec=L-(raw-b)
  chose=rec>(LOW+EQUAL)/2
  print('width',width,'input size/correct for low then equal',[(sum(label==j).item(),int(sum((label==j)&(chose==label)))) for j in range(2)],'bias',np.round(np.percentile(rec-b,[2.5,50,97.5]),4))
 return bias
def fit(z,xcol='x',use='res',l=L,w=np.inf,kind='orbit'):
 x=z[xcol].values
 y=z[use].values
 D=tangent(z)
 if kind=='raw':D=D[:,:0]
 r=vanish(D,y-response(x,l,w)*x)
 v=vanish(D,x)
 b=-v@r/(v@v)
 s=np.sum((r+v*b)**2)
 dof=len(x)-D.shape[1]-1
 score=lambda t:np.sum((r+v*t)**2)
 return np.array([b,np.sqrt(s/dof/(v@v)),np.sqrt(s/dof),np.linalg.norm(v),s,score(LOW),score(EQUAL),vanish(D,y)@vanish(D,y)])
def delete(z,block,**kw):
 best=fit(z,**kw)
 r=np.array([fit(z[block!=j],**kw)[0] for j in np.unique(block)])
 return np.r_[best,np.std(r)*np.sqrt(len(r)-1),r.min(),r.max()]
