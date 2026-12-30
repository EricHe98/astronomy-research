"""Retrospective three-star fits to the continuum-divided detector pixels."""
import numpy as np
from extract import pixels,template
from lines import TARGET
from orbit import projected
from obtain import stars
from functools import lru_cache
@lru_cache(None)
def target():
 a,b=zip(*(pixels(TARGET,s) for s in ('fit','reserve')))
 return np.concatenate(a),np.concatenate(b)
CONFIG=((6600,4.,18),(4200,4.5,7),(5500,4.5,7))
@lru_cache(48)
def grid(j,params):
 x=target()[1][:,j,0]
 g=np.arange(np.floor(x.min())-235,np.ceil(x.max())+236)
 t=template(g,*params)
 return g[0],t,np.gradient(t)
def cache(config=CONFIG):
 m,p=target()
 data=[]
 for night in p:
    for j,(x,y,w) in enumerate(night):
        ok=w>0
        if ok.sum()<50:data.append(None);continue
        base=[grid(j,q)for q in config]
        offset=base[0][0]
        X=x[ok]-offset
        t,dt=np.array([a[1]for a in base]),np.array([a[2]for a in base])
        data.append((X,y[ok],np.sqrt(w[ok]),t,dt))
 return data
def solve(data,design,start,keep=None,niter=10):
 # Design maps system parameters to three independent velocities per epoch.
 a=start.copy()
 if keep is None:keep=np.ones((len(design),3),bool)
 idx=np.flatnonzero(keep.ravel())
 for it in range(niter):
    vel=design@a
    chi=np.zeros_like(keep,float)
    H=np.zeros((len(keep),3,3,3))
    h=np.zeros((len(keep),3,3))
    scale=np.zeros((len(keep),3,4))
    for l in idx:
        if data[l] is None:continue
        i,j=divmod(l,3)
        x,y,s,t,dt=data[l]
        # Uniform 1 km/s grid interpolated with a differentiable cubic.
        xx=x-vel[i,:,None]
        k=xx.astype(int)
        f=xx-k
        r=np.arange(3)[:,None]
        v=t[r,k];d=dt[r,k]
        b=t[r,k+1]-v
        b1=b-d;b2=dt[r,k+1]-d
        c=3*b1-b2;e=b2-2*b1
        z=v+f*(d+f*(c+f*e))
        dz=-(d+f*(2*c+3*f*e))
        X=np.vstack((z*s,s))
        inv=np.linalg.pinv(X@X.T,rcond=1e-9)
        w=inv@(X@(s*y))
        res=y*s-w@X
        D=dz*(s*w[:3,None])
        D-=((D@X.T)@inv)@X
        scale[i,j]=w
        chi[i,j]=res@res
        H[i,j]=D@D.T
        h[i,j]=D@res
    P=design.transpose(0,2,1)
    normal=(P@H.sum(1)@design).sum(0)
    cov=np.linalg.pinv(normal,rcond=1e-9)
    step=cov@np.einsum('nij,nj->i',P,h.sum(1))
    if np.max(abs(step))<.0001 or it==niter-1:break
    a+=step*min(1.,3/np.max(abs(step)))
 return a,chi,scale,cov,vel,H,h
def matrix():
 m=target()[0]
 u=projected(m[:,0],stars().loc[TARGET])
 P=np.zeros((len(u),3,5))
 P[:,:,:3]=np.eye(3)
 P[:,0,3]=u;P[:,1,4]=-u
 return P
START=np.array([-12.,-12.,-10.,49.,113.])
def show(q):
 a,ci,sc,cov,v,*_=q
 print("%.2f"%ci.sum(),a.round(3),np.sqrt(cov.diagonal()).round(3),np.median(sc[ci>0],axis=0).round(3),flush=True)
if __name__=='__main__':
 d=cache()
 p=matrix()
 q=solve(d,p,START)
 show(q)
 for j in range(3):show(solve(d,p,q[0],np.tile(np.arange(3)==j,(25,1))))
 for pl in np.unique(target()[0][:,2]):
    print(pl,end=" ");show(solve(d,p,q[0],np.tile((target()[0][:,2]==pl)[:,None],(1,3))))
