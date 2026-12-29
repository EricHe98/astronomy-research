"""Frozen conditional forecasts. No future photometry required."""
from body import *
from scipy.optimize import minimize_scalar

LATE=[15261,15505]
LAST=[17835]
def harmonic(m,d,season=False):
 t,w,X,Z,_,r=prepare(m,d,season)
 f=np.arange(2/REF[m]/1.03,2/REF[m]/.97,1./(12*np.ptp(t)))
 def loss(freq):
  g=np.exp(2j*np.pi*t*freq)*w
  h=Z@np.c_[g.real,g.imag]
  e=r-h@np.linalg.lstsq(h,r,rcond=None)[0]
  return float(e@e)
 p=[]
 for start in range(0,len(f),1000):
  g=np.exp(2j*np.pi*t[None,:]*f[start:start+1000,None])*w
  U=np.linalg.qr((np.stack([g.real,g.imag],axis=1)@Z).transpose(0,2,1))[0]
  p.extend(np.sum((U.transpose(0,2,1)@r)**2,axis=1))
 p=np.array(p)
 peaks=find_peaks(p,distance=6)[0]
 out=[]
 for j in peaks[np.argsort(-p[peaks])[:8]]:
  fit=minimize_scalar(loss,method='bounded',bounds=(f[j-1],f[j+1]),options={'xatol':1e-11})
  q=fit.x;cost=loss(q)
  a=np.column_stack([X,sine(t,q)])
  b=np.linalg.lstsq(a*w[:,None],d[:,1]*w,rcond=None)[0]
  out.append([cost,2/q,*b])
 return np.array(sorted(out))
def future(i):
 tmp=np.array(list(geometry(i).values()))
 rows=[]
 for g in np.unique(tmp[:,16]):
  row=np.mean(tmp[tmp[:,16]==g],axis=0)
  rows.append(np.r_[row[0],0.,row[3],0.,0.,.075,0.,g,row[4:10],i,0.])
 return np.array(rows)

def forecast(m,d,model,p):
 t=d[:,0]-T0
 if model.startswith('sine'):
  return np.column_stack([X0(d,False),sine(t,2/p[1])])@p[2:]
 return X0(d,False)@p[8:]+project(sight(d,m),t,p[1:8])
def candidates(m,d,saved=False):
 def fits(free):
  if saved:return np.load(C/f'fit2-{m}-{free}.npy')
  return calculate(m,d,free)
 models={}
 for name,fit in [('sine',harmonic(m,d)),('fixed',fits(False)),('wobble',fits(True))]:
  for j,p in enumerate(fit[:3]):
   models[name+str(j)]=p
  if name=='wobble':
   for key,sgn in [('prograde',1),('retrograde',-1)]:
    pool=fit[fit[:,5]*sgn>0]
    if len(pool):models[key]=pool[0]
 return models

def save(which,saved=False):
 dtest=np.concatenate([future(i) for i in (LATE if which==1 else LAST)])
 pars={}
 for m in [0,1]:
  train=combine(m,ids=IDS if which==1 else IDS+LATE)
  for key,p in candidates(m,train,saved).items():
   pars[m,key]=p
   pred=forecast(m,dtest,key,p)
   print(m,key,round(p[0],1),f'{p[1]:.8f}',f'{np.ptp(pred):.2f}',flush=True)
 with (ROOT/f'forecast{which}.csv').open('w',newline='') as f:
  wr=csv.writer(f,lineterminator='\n')
  wr.writerow(['moon','model','cost','period','b0','b1','b2','b3','b4','b5','b6','b7','b8',*[f'{int(a[14])}.{int(a[7])}' for a in dtest]])
  for (m,key),p in pars.items():
   pred=forecast(m,dtest,key,p)
   wr.writerow([m,key,*[f'{x:.14g}' for x in p],*['']*(11-len(p)),*[f'{y:.6f}' for y in pred]])
if __name__=='__main__':
 import sys
 save(int(sys.argv[1]))
