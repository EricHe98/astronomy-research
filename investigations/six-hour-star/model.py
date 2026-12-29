from timing import *
PAB=19.2654
F=1/.252527
def phi(t):return ((t+2457000.-2443158.705)/PAB+.5)%1-.5
def away(t,x=1):
 a=phi(t)
 return (abs(a)>.08*x)&(abs(a-.36)>.07*x)
def design(t,f,h=3,order=3):
 u=t-t.mean()
 return np.column_stack([np.vander(u,order+1,increasing=True),wave(t,f,h)])
def chunks(t,span):
 g=((t-t.min())/span).astype(int)
 for i in np.unique(g):
  yield np.where(g==i)[0]
def part(t,y,f,span=2,h=3,order=3):
 out=[]
 for j in chunks(t,span):
  if np.ptp(t[j])<.45*span or len(j)<max(18,h*2+order+5):continue
  X=design(t[j],f,h,order)
  b=ls(X,y[j]);r=y[j]-X@b
  sig=np.sqrt(np.diag(np.linalg.inv(X.T@X)))[order+1]*np.std(r,axis=0)
  out.append((np.mean(t[j]),b[order+1],b[order+h+1],sig,b[order+2],b[order+h+2]))
 return np.array(out)
def forward(t,delta=0):
 return np.column_stack([orbit(t,19.2654,1424.97-7000,.27,314,181),orbit(t,96.56,1183.4-7000+delta,.815,252,208)])
def clocks(x,ap=2,span=2,mask=1,f=F,h=3,order=3):
 z=[]
 for sec in np.unique(x[:,1]):
  t,y=x[x[:,1]==sec][:,[0,ap]].T
  k=away(t,mask)
  d=part(t[k],y[k],f,span,h,order)
  z.append(np.c_[d,sec+0*d[:,0]])
 return np.vstack(z)
def campaign(s):
 return np.searchsorted([10,50,80],s)
def fitclock(d,f=F,slopes=False,each=False,scale=False,delta=0):
 t,a,b,e,c,q,s=d.T
 g=campaign(s) if not each else s
 w=a+1j*b
 v=np.array([np.mean(w[g==i]) for i in g])
 lags=np.angle(w/v)*86400/(TAU*f)
 base=(g[:,None]==np.unique(g)).astype(float)
 base=np.c_[base,base*(t-t.mean())[:,None] if slopes else t-t.mean()]
 y=lags
 D=forward(t,delta)
 def reg(X):
  u=ls(X,y);r=y-X@u;sig=r.std()*np.sqrt(np.diag(np.linalg.inv(X.T@X))*len(y)/(len(y)-X.shape[1]))
  return np.round(u[-2:],2),np.round(sig[-2:],2),np.round(np.std(r),1)
 print('scatter',np.std(y).round(),reg(base),'A',reg(np.c_[base,D[:,0]]),'C',reg(np.c_[base,D[:,1]]),'both',reg(np.c_[base,D]))
 return np.c_[s,t,abs(w),np.angle(w),e,lags,D]
