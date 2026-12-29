"""Retrospective physical scaling of the light in the resolved wings."""
import numpy as np
from scipy.optimize import minimize_scalar
from tests import runs, split

def variables(x,harm=1):
    a=np.radians(x.pa.to_numpy()*2)
    C=np.column_stack([np.ones(len(a))]+[f(a*j) for j in range(1,harm+1) for f in (np.cos,np.sin)])
    ref=np.percentile(x.mag[split(x)],10)
    F=10**(-.4*(x.mag.values-ref))
    y=1-np.exp(-x.res.to_numpy())
    return C,F,y,runs(x)

def exponent(x,harm=1,zero=0.,uniform=False,add=None,astro=False):
    C,F,y,g=variables(x,harm)
    y=y-zero
    # Fit in fractional contrast units. Equal-run and calibration-floor
    # sensitivity are reported separately.
    w=1/np.sqrt(np.bincount(g)[g]) if uniform else np.ones(len(F))
    w=w/w.mean()
    def loss(beta,mask,full=False):
        X=C*F[:,None]**(beta-1)
        if add is not None:X=np.c_[X,add]
        A=X*w[:,None]
        b=np.linalg.lstsq(A[mask],(y*w)[mask],rcond=None)[0]
        r=(y-X@b)*w
        return (r,b) if full else r[mask]@r[mask]
    def one(mask):
        return minimize_scalar(loss,bounds=(-.6,2),method="bounded",args=(mask,),options={'xatol':1e-7}).x
    beta=one(g>=0)
    b=np.array([one(g!=j) for j in range(g[-1]+1)])
    se=b.std()*np.sqrt(len(b)-1)
    rms=[np.sqrt(loss(v,g>=0)/len(g)) for v in (0.,beta,1.)]
    return np.array([beta,se,b.min(),b.max(),*rms])


def blend(x,variable=False):
    """One point at a fixed offset, total light measured by Gaia.
    Visibility modulus is exact for untruncated profiles with common PSF.
    """
    from scipy.optimize import least_squares
    C,F,y,g=variables(x)
    a=np.deg2rad(x.pa.values)
    k=2*np.pi*2/(18*58.934)
    def residual(p):
        r,phi,b=p[:3]
        h=b*(F.min()/F)**(1-p[3] if variable else 1)
        pred=1-abs(1+h*(np.exp(1j*k*r*np.cos(a-phi))-1))
        return pred-y
    fits=[least_squares(residual,[r,p,.08]+([.5] if variable else []),
        bounds=([0,-np.inf,0]+([0] if variable else []),[480,np.inf,1]+([1] if variable else [])))
        for r in [45,125,240,400] for p in np.arange(0,np.pi,np.pi/6)]
    q=min((f for f in fits if f.success),key=lambda f:f.cost)
    r,phi,b=q.x[:3]
    return np.array([r,np.degrees(phi)%180,b,(q.x[3] if variable else 0),np.sqrt(np.mean(q.fun**2))])

def local(x,h):
    dt=abs(x.mjd.values[:,None]-h.mjd.values)
    same=(dt<.008)&(x.fov.values[:,None]==h.fov.values)
    gate=x.cls.values[:,None]==h.cls.values
    dm=abs(x.mag.values[:,None]-h.mag.values)
    dc=abs(x.color.values[:,None]-h.color.values)
    for mask in (same,same&gate,same&gate&(dc<.6)&(dm<.9),same&(dc<.3)&(dm<.5)):
        use=mask.any(1)
        w=x[use].copy()
        w['res']=w.res-np.array([np.median(h.res.values[ok]) for ok in mask[use]])
        yield w

def mean_angle(x):
    from shape import broadening
    g=runs(x)
    az,A,m=broadening(x)
    samples=np.array([broadening(x[g!=j]) for j in range(g[-1]+1)])
    err=((samples[:,0]-az+90)%180-90).std()*np.sqrt(g[-1])
    return np.array([az,err,A,samples[:,1].std()*np.sqrt(g[-1]),m])

def contrasts(x):
    from scipy.optimize import minimize_scalar
    C,F,y,g=variables(x)
    def solve_for(mask):
        def calc(beta):
            A=C*F[:,None]**(beta-1)
            return A@np.linalg.lstsq(A[mask],y[mask],rcond=None)[0]
        beta=minimize_scalar(lambda b:np.sum((y[mask]-calc(b)[mask])**2),bounds=(-.6,2),method='bounded').x
        both=np.c_[C,C/F[:,None]]
        alt=both@np.linalg.lstsq(both[mask],y[mask],rcond=None)[0]
        return np.stack((calc(0.),calc(1.),calc(beta),alt),axis=1)
    held=np.copy(split(x))
    output=[]
    for train in [True,False]:
        residuals=[]
        for j in np.unique(g):
            if train and held[g==j][0]:continue
            pred=solve_for(held if train else g!=j)
            residuals.append(((y[:,None]-pred)[g==j]**2).mean(0))
        errors=np.array(residuals)
        output.append(np.sqrt(errors.mean(0))*1000)
        output.append((errors[:,:2]>errors[:,[2]]).sum(axis=0))
        diff=errors[:,:2]-errors[:,[2]]
        output.append(diff.mean(0)/diff.std(0,ddof=1)*np.sqrt(len(diff)))
    return output

def point_prediction(x,fit,i):
    _,F,_,_=variables(x)
    r,phi,m,beta,_=fit
    light=m*(F.min()/F)**(1-beta)
    pro=r*np.cos(np.deg2rad(x.pa.values-phi))
    return 1-np.abs(1+light*(np.exp((2j*np.pi*i/(18*58.934))*pro)-1))
