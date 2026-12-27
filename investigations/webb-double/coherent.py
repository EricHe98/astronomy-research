"""Compress the flux likelihood into short blocks, retaining mode covariances."""
import numpy as np
from scipy.optimize import minimize
from timing import TAU,FREQ,DAY,T0,shape

def normal(lc,width=2.):
    # Within each contiguous block use one delay and phase adjustment per mode.
    # Sampling phases for the six rapid pulsations themselves are always exact.
    t=lc[:,0]
    out=[]
    for first in np.split(np.arange(len(t)),np.where((np.diff(t)>.4)|(np.diff(lc[:,4])!=0))[0]+1):
        for j in np.split(first,np.where(np.diff(np.floor((t[first]-t[first[0]])/width)))[0]+1):
            v=t[j]
            phi=TAU*(v[:,None]-T0)*FREQ
            A=np.c_[np.cos(phi),np.sin(phi)]
            out.append(np.r_[lc[j[0],4],v.mean(),len(j),(A.T@A)[np.triu_indices(12)],A.T@lc[j,1],lc[j,1]@lc[j,1]])
    return np.asarray(out)

def calc(d):
    t=d[:,1]
    w=np.zeros((len(t),12,12))
    i,j=np.triu_indices(12)
    w[:,i,j]=w[:,j,i]=d[:,3:81]
    observed=d[:,81:93]
    ratio=TAU*FREQ[None,:]/DAY
    def get(theta,drift=0.,slope=None,full=False):
        p,e,omega,tp,a,b=theta
        t1=(t-T0)*.001
        delays=shape(t,theta)[:,None]*np.r_[a,a,a,-b,-b,-b]+drift*t1[:,None]**2
        if slope is not None:delays+=t1[:,None]*slope[None,:]
        r=delays*ratio
        co,si=np.cos(r),np.sin(r)
        # X(t-tau)=[cos, sin] @ [[cos,-sin],[sin,cos]].
        M=np.zeros_like(w)
        k=np.arange(6)
        M[:,k,k]=M[:,k+6,k+6]=co
        M[:,k,k+6]=-si
        M[:,k+6,k]=si
        T=M.swapaxes(1,2)
        N=np.sum(T@w@M,axis=0)
        rhs=(T@observed[:,:,None]).sum(axis=0)[:,0]
        amps=np.linalg.solve(N,rhs)
        if full:return amps,M,w,observed
        return (d[:,-1].sum()-rhs@amps)/(1.e6*sum_n)
    sum_n=d[:,2].sum()
    return get

def fit_flux(d,initial,common=False,freq=True):
    func=calc(d)
    scale=np.r_[3.,.1,25.,25.,40.,40.,100.,np.full(6,40.)]
    base=np.r_[initial,np.zeros(7)]
    use=np.r_[np.ones(6,bool),common,np.full(6,freq)]
    def expand(x):
        z=base.copy()
        z[use]+=x*scale[use]
        return z
    def loss(x):
        z=expand(x)
        return func(z[:6],z[6],z[7:])
    bounds=[(-5,5),(-initial[1]/.1,(.7-initial[1])/.1)]+[(None,None)]*(use.sum()-2)
    res=minimize(loss,np.zeros(use.sum()),method='L-BFGS-B',bounds=bounds,options={'ftol':1e-13,'gtol':1e-9,'eps':1.e-5,'maxiter':130})
    if not res.success:raise RuntimeError(res.message)
    return expand(res.x),res.fun
