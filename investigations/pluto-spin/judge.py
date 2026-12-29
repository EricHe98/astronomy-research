"""Score the recorded predictions. Slots match actual visit times, including losses."""
from forecast import *
def read(which,m):
 out={}
 with open(ROOT/f'forecast{which}.csv') as f:
  rdr=csv.reader(f)
  cols=next(rdr)[13:]
  for row in rdr:
   if int(row[0])!=m:continue
   params=np.array([float(v) for v in row[2:13] if v])
   out[row[1]]=(params,dict(zip(cols,map(float,row[13:]),strict=True)))
 return out
def fitloss(obs,pred,sigma,X=None):
 r=(obs-pred)/sigma
 if X is not None:
  a=X/sigma[:,None]
  r-=a@np.linalg.lstsq(a,r,rcond=None)[0]
 return float(r@r)
def projection(x,y,err,groups,X,draws=32768):
 u=X/err[:,None]
 z=np.eye(len(x))-u@np.linalg.pinv(u)
 v=z@(x/err);r=z@(y/err)
 val=float(r@v)
 power=float(v@v)
 # Residual-cluster sign test. Refit nuisance columns in each draw by orthogonality.
 rng=np.random.default_rng(11971)
 a=np.array([np.sum((v*r)[groups==g]) for g in np.unique(groups)])
 if len(a)<=17:
  signs=1-2*(np.arange(2**len(a))[:,None]>>np.arange(len(a))&1)
 else:
  signs=rng.choice([-1,1],size=(draws,len(a)))
 return val/power,power,2*val-power,int(np.sum(signs@a>=val-1e-9)),len(signs)
def colors(d):
 seasons=d[:,14]
 x=d[:,2]
 a=(seasons[:,None]==np.unique(seasons))*1.
 return np.column_stack([a,a*x[:,None]])
def compare(which,m,d,mode='main',floor=.075,detail=False):
 pars=read(which,m)
 keys=[f"{int(row[14])}.{int(row[7])}" for row in d]
 y=d[:,1].copy();err=np.maximum(d[:,5],floor)
 if mode=='wide':y+=d[:,15]
 X=colors(d)
 g=np.cumsum(np.diff(d[:,0],prepend=d[0,0])>.25)
 ids=np.unique(d[:,14]);base={}
 if detail:print('moon',m,'test',which,'trials',len(d),np.bincount(g))
 for name,(p,locked) in pars.items():
  pred=forecast(m,d,name,p)
  pts=np.array([locked[key] for key in keys])
  q=[fitloss(y[sel],pred[sel],err[sel]) for i in ids if (sel:=d[:,14]==i).any()]
  centered=fitloss(y,pred,err,X[:,:len(ids)])
  score=fitloss(y,pred,err,X)
  light=X0(d,False)@(p[2:5] if name.startswith('sine') else p[8:])
  s,power,gain,n,den=projection(pred-light,y-light,err,g,X) if len(d)>X.shape[1] else [np.nan]*5
  base[name]=np.r_[q,sum(q),centered,score,s,power,gain,n,den,np.max(abs(pred-pts))]
  if detail:print(name[:8],*np.round(base[name],3))
 return base

def diagnose(which,m,d):
 pars=read(which,m)
 p=pars['sine0'][0];q=2/p[1]
 for i in np.unique(d[:,14]):
  t,y,ang,_,_,sig=d[d[:,14]==i].T[:6]
  sig=np.maximum(.075,sig)
  y=y-X0(d[d[:,14]==i],False)@p[2:5]
  if len(y)<5:continue
  X=np.column_stack([np.ones(len(t)),ang,sine(t-T0,q)])
  a=X/sig[:,None]
  cov=np.linalg.inv(a.T@a)
  cf=cov@(a.T@(y/sig))
  phase=np.angle(complex(*cf[2:])/complex(*p[-2:]))/(2*np.pi)
  print(i,'n',len(y),'amp phase ref, fit, diff',np.round([np.linalg.norm(p[-2:]),np.linalg.norm(cf[2:]),phase],4),
    'free chi, base', np.round([fitloss(y,0,sig,X),fitloss(y,0,sig,X[:,:2])],2))
def examine(which,ids):
 for m in (0,1):
  d=combine(m,ids=ids)
  compare(which,m,d,detail=True)
  diagnose(which,m,d)
  for mode in ['wide','ap','all','low','high']:
   dx=combine(m,5 if mode=='ap' else 4,ids,mode!='all')
   b=compare(which,m,dx,mode,{'low':.05,'high':.10}.get(mode,.075))
   print(mode,len(dx),'sine gain, fixed vs wobble',b['sine0'][-4].round(1),np.round((b['fixed0']-b['wobble0'])[:len(ids)+2],2))
if __name__=='__main__':
 examine(1,LATE)
