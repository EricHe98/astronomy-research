"""Retrospective transport of the published RV solution to independent epochs."""
from clocks import *
from scipy.optimize import least_squares
from scipy.linalg import cholesky,solve_triangular
from pathlib import Path
HERE=Path(__file__).resolve().parent
def split(rv):
 d=rv[rv.name=='J0852+5142'].copy()
 a=pd.read_csv(C/'sloan.csv');a=a[a.id==d.id.iloc[0]]
 w=pd.read_csv(C/'v20.csv');w=w[(w.id==d.id.iloc[0])&w.good].sort_values('t')
 assert len(w)==len(d.query('site=="S"'))
 m=np.abs(a.TAI.to_numpy()[:,None]-w.t.to_numpy()[None,:])<5
 assert (m.sum(1)==1).all() and (m.sum(0)<=1).all()
 q=d[d.site=='S'].copy();ix=q.index[m.argmax(1)]
 d['old']=d.index.isin(ix)
 d.loc[ix,'original']=a.RV.to_numpy()
 d.loc[ix,'sigma']=a.eRV.to_numpy()
 return d
def cov(d,floor=12,extra=10):
 h=np.floor(d.time.to_numpy())
 return np.diag(d.err.to_numpy()**2+extra**2)+floor**2*(h[:,None]==h[None,:])
def basis(d,p,desi=True):
 f=1440/p;ang=2*np.pi*f*(d.time.values-59933);h=np.sinc(f*d.s.values/86400)
 x=np.c_[np.ones(len(d)),h*np.sin(ang),h*np.cos(ang)]
 if desi and (d.site=='D').any():x=np.c_[x,d.site.values=='D']
 return x
def solve(d,p,floor=12,extra=10):
 L=np.linalg.cholesky(cov(d,floor,extra));a=np.linalg.inv(L)
 def fun(p):
    x=a@basis(d,p);y=a@d.v.values
    c=np.linalg.lstsq(x,y,rcond=None)[0]
    return y-x@c,c
 df=.44/np.ptp(d.time.values)
 opt=minimize_scalar(lambda df:np.sum(fun(1440/(1440/p+df))[0]**2),bounds=(-df,df),method='bounded',options={'xatol':1.e-11})
 period=1440/(1440/p+opt.x)
 r,c=fun(period)
 def residual(u):return a@(d.v.values-basis(d,u[0])@u[1:])
 m=least_squares(residual,np.r_[period,c],xtol=1.e-11)
 return m.x,np.linalg.inv(m.jac.T@m.jac),sum(m.fun**2)
def compare(d):
 a=d[d.old].copy();a['v']=a.original;a['err']=a.sigma
 h=d[~d.old];b=h[h.site=='S'];de=h[h.site=='D']
 print('sets',len(a),len(b),len(de))
 print('old',fit(a,lo=.03,hi=8,top=6)[1])
 print('new',fit(h,lo=.03,hi=8,top=6)[1])
 for p in [2791,2957,948,2609]:
    print('joint',p,solve(d,p)[0],solve(d,p)[-1])
    u,V,r=solve(a,p)
    pred=basis(h,u[0],False)@u[1:];e=h.v.values-pred
    print('forecast',u,np.sqrt(V.diagonal()),r,'chi',e[h.site=='S']@np.linalg.solve(cov(b),e[h.site=='S']),'D',np.diff(pred[h.site=='D']),np.diff(de.v))
 print('new points',b[['time','v','err']].round(2).to_string(index=False))
 print('x',d[['time','original','sigma','v']][d.old].head())
