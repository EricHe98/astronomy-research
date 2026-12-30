"""Explore the Kepler timing valley, using sky-plane speed and distance as separate predictions."""
import tempfile,ctypes,subprocess
from functools import lru_cache
from scipy.integrate import DOP853
from scipy.optimize import least_squares
from dynamics import state,G,MODES,EARTH
from model import K
import numpy as np

T0=4969.305
RS=.97*.00465046726
TABLE=np.vstack([DOP853.A,DOP853.B])

@lru_cache()
def build():
    with tempfile.TemporaryDirectory() as d:
        path=d+"/model.so"
        subprocess.run(["g++","-O3","-shared","-std=c++17","-fPIC","integrate.cpp","-o",path],check=True)
        lib=ctypes.CDLL(path)
    arr=np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS")
    lib.run.argtypes=[arr,arr,arr,ctypes.c_double,ctypes.c_double,arr,ctypes.c_int]
    return lib

def fast(p,span=1460,h=.62,sign=1,mass=EARTH):
    m,q=state(p,sign=sign,mass=mass)
    # Begin one step early to bracket the initial c conjunction.
    a=np.empty((2300,4))
    n=build().run(q,G*m,TABLE,h,span,a,len(a))
    assert n>0
    a=a[:n]
    a[:,1]+=T0
    return a

def getpred(p,obs,rs=RS,h=.62,span=1460):
    a=fast(p,h=h,span=span)
    out=np.zeros((len(obs),3))
    for j in (0,1):
        m=obs[:,0]==j
        g=a[a[:,0]==j]
        i=obs[m,1].astype(int)-1
        if len(g)<=max(i) or abs(g[0,1]-[4977.25,4969.305][j])>3: return np.full_like(out,1e4)
        time,r,speed=g[i,1:].T
        t14=48*np.sqrt(np.maximum(0,((1+K[j])*rs)**2-r*r))/speed
        out[m]=np.column_stack([time,t14,r/rs])
    return out

from pathlib import Path
cache=Path('../../data/cache/kepler-9')

def objective(p,obs,shape=True,tfloor=1.0,dfloor=4.0,rs=RS,h=.62):
    time,dur,impact=getpred(p,obs,rs=rs,h=h).T
    a=(time-obs[:,3])*1440/np.hypot(60*obs[:,5],tfloor)
    if not shape:return a
    b=(dur-obs[:,4])*60/np.hypot(60*obs[:,6],dfloor)
    return np.r_[a,b]

def fit(p0,obs,which=None,steps=60,**kw):
    if which is None:which=np.arange(13)
    p=p0.copy()
    def f(x):
        p[which]=x
        return objective(p,obs,**kw)
    # Scale for differences with respect to elements (period and angles included).
    eps=np.array([.0001,2.e-8,.00000015,.00004,.00010,.0001,.0001,4.e-8,.00000015,.00004,.00004,.0001,.0001])[which]
    def jac(x):
        v=f(x)
        return np.stack([(f(x+dx)-v)/a for dx,a in zip(np.diag(eps),eps)],axis=1)
    lo=np.array([15,19.19,.001,88.1958,-720,240,10,38.9,.001,88.8707,-20,100,245])
    hi=np.array([70,19.4,.20,91.8042,720,330,55,39.2,.20,91.1293,20,245,330])
    res=least_squares(f,np.clip(p[which],lo[which],hi[which]),bounds=(lo[which],hi[which]),jac=jac,max_nfev=steps,x_scale='jac',ftol=1.e-8,xtol=1.e-11)
    r=f(res.x)
    return p.copy(),np.sum(r[:len(obs)]**2),np.sum(r[len(obs):]**2),res.nfev,res.optimality

def basefit(p0,obs,fixed=True,**kw):
    q=np.array([1,5,7,12])
    x=fit(p0,obs,which=q,steps=8,shape=False)[0]
    return fit(x,obs,which=np.arange(int(fixed),13),**kw)
