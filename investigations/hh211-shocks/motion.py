"""Matched translation of two shock cutouts. No velocity or PA in the search."""
from pathlib import Path
import numpy as np
from scipy import ndimage as nd
from scipy.signal import fftconvolve
from scipy.optimize import minimize
from register import LABEL,XY,AXIS,CROSS,DX

def correlate(z,dx,r,smooth=.038,detrend=.26,part=None):
    # Bright isolated knots or extended arcs. Correlate a disk in epoch 1
    # with shifted pixels in epoch 2 and re-fit the local background and scale.
    a,b=z.astype(float)
    u=(np.arange(len(a))-len(a)//2)*dx
    x,y=np.meshgrid(u,u)
    mask=np.hypot(x,y)
    weight=np.clip(4*(1-mask/r),0,1)
    if part is not None:
        d=part[0]*x+part[1]*y
        weight*=np.clip(.5+d/(r*.22),0,1)
    ok=np.isfinite(z)
    frac=np.mean(ok[:,mask<=r])
    if frac<.9: return np.full(6,np.nan)
    def remove(v):
        if not np.all(np.isfinite(v)):
            idx=nd.distance_transform_edt(~np.isfinite(v),return_indices=True,return_distances=False)
            v=v[tuple(idx)]
        q=nd.gaussian_filter(v,smooth/dx)
        return q-nd.gaussian_filter(v,detrend/dx) if detrend else q
    a,b=remove(a),remove(b)
    weight/=weight.sum()
    a-=np.sum(weight*a)
    norm=np.sqrt(np.sum(weight*a*a))
    # Compute a full integer-shift map, then interpolate the best solution.
    def conv(k,t):return fftconvolve(t,k[::-1,::-1],mode='same')
    s0=conv(weight,b)
    s2=conv(weight,b*b)
    score=conv(weight*a,b)/(norm*np.sqrt(np.maximum(1e-14,s2-s0*s0)))
    score[np.maximum(abs(x),abs(y))>.35]=-np.inf
    m,n=np.unravel_index(np.argmax(score),score.shape)
    center=np.array([u[n],u[m]])
    peak=score[m,n]
    secondary=score[np.hypot(x-center[0],y-center[1])>.14].max()
    j,i=np.nonzero(weight>0)
    w=weight[j,i]
    f=a[j,i]
    spline=nd.spline_filter(b)
    def objective(v):
        shift=nd.map_coordinates(spline,[j+v[1],i+v[0]],order=3,prefilter=False)
        shift-=np.sum(w*shift)
        return -np.sum(w*f*shift)/(norm*np.sqrt(np.sum(w*shift**2)))
    fit=minimize(objective,center/dx,method="L-BFGS-B",bounds=[(-.35/dx,.35/dx)]*2,tol=1e-11)
    if not fit.success:raise ArithmeticError(fit.message)
    return np.r_[fit.x*dx,-fit.fun,peak-secondary,norm,frac]

def basis(i):
    sign=-1 if i<2 else 1
    return sign*np.array([AXIS,CROSS])

def fit_all(pair,band,i):
    dx=DX[band]
    r=.75 if i<7 else 1.3
    trials=[{},dict(r=r*.75),dict(r=r*1.25),dict(smooth=.07),dict(smooth=.018),dict(detrend=.45),dict(detrend=None)]
    trials.extend(dict(part=k) for k in [AXIS,-AXIS,CROSS,-CROSS])
    return np.stack([correlate(pair,dx,**({'r':r}|kw)) for kw in trials])

def show(file,idx):
    with np.load(file) as f:
        z=f['images']
        band=str(f['band'])
        for i in idx:
            a=fit_all(z[i],band,i)
            v=a[:,:2]@basis(i).T
            print(LABEL[i],"primary",a[0].round(4),"proj",v[0].round(4),"axial",v[1:,0].round(3))
