"""Low-e and low-i kinematic fit. Distance unit km, angular frequencies in degrees/day."""
import numpy as np
from scipy.optimize import least_squares,brentq
from scipy.linalg import solve_triangular
from forecast import REF,PHASE,RATE,TURN,DIST
from geometry import plane,xyz,POLE,sky,position
from rings import uv
def deg(x):return np.deg2rad(x)
def speed(r):
 q=(25559/r)**2
 a=1.5*.003341*q;b=-1.875*(-3.04e-5)*q**2
 v=1+a+b
 n=86400*np.rad2deg(np.sqrt(5793950.61*v/r**3))
 # radial and vertical epicyclic frequencies for equatorial J2 and J4
 return n,n*(1-np.sqrt((1-a-3*b)/v)),n*(1-np.sqrt((1+3*a+5*b)/v))
def pointing(k,t):
 u=position(k,799,t)
 return np.linalg.solve(sky(u)@plane(),(sky(u)@(-xyz(*POLE)))[...,None])[...,0]
def measure():
 from arc import getready,fit,loadst
 rows=[]
 for j in range(16):
  k=j//10
  g=getready(j);t=g['a'].mean()
  lon,rad=fit(loadst(j)[:,...][0].mean(0))[:2]*100.
  ref=[57.4,71.8][k]+896*(t-REF[k])
  n=pointing(k,g['t'].mean())
  rows.append([k,t,ref+np.rad2deg(lon/56150.),56150+rad,*n])
 return np.array(rows)
def xy(data):
 return data[:,3,None]*uv(deg(data[:,2]))
def model(p,rate,data):
 # phase at first epoch and differential phase over the 247-day interval
 d,df,ec,es,ic,isn=p
 t=data[:,1]-REF[0]
 n=rate+df/np.diff(REF)[0]
 a=brentq(lambda x:speed(x)[0]-n,54000.,58000.)
 _,aps,node=speed(a)
 L=deg(PHASE[0]+d+n*t)
 M=L-deg(aps*t);F=L-deg(node*t)
 dr=-(ec*np.cos(M)+es*np.sin(M))
 da=2*n/(n-aps)*(ec*np.sin(M)-es*np.cos(M))
 h=ic*np.sin(F)-isn*np.cos(F)
 return a*((1+dr[:,None])*uv(L+da)+h[:,None]*data[:,4:6])
def solve(data,stat,sys,n,params=6):
 cov=np.diag(stat**2)+(data[:,0,None]==data[None,:,0])*np.outer(sys,sys)
 L=np.linalg.cholesky(cov)
 def res(p):
  m=model(np.pad(p,(0,6-len(p))),n,data)
  return solve_triangular(L,m-xy(data),lower=True).ravel()
 fit=least_squares(res,np.zeros(params))
 covp=np.linalg.inv(fit.jac.T@fit.jac)
 return fit.x,2*fit.cost,np.sqrt(np.diag(covp)),covp
def summary_fit(data,sig,floor):
 for i,n in zip(TURN,RATE):
  x=[]
  for j in [2,4,6]:
   p,chi,err,cov=solve(data,sig,floor,n,j)
   x.append(chi)
  print(i,np.round(x,2),np.round(p,5),'e',round(np.linalg.norm(p[2:4]),5),'i',round(np.rad2deg(np.linalg.norm(p[4:])),3),'err',err.round(5))
if __name__=="__main__":
 d=measure()
 summary_fit(d,np.full(len(d),110.),np.full(len(d),90.))
