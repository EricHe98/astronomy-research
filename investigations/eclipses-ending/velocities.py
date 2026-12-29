"""Test epoch radial velocities without refitting orbital phase."""
import numpy as np
from astropy.time import Time
from dynamics import predict, SYSTEMS
from calibrate import shift

def series(f):
    t=Time(2455197.5,f.obs_time_rv.to_numpy(),format="jd",scale="tcb").tdb.jd-2400000
    return np.c_[t,f.radial_velocity,f.radial_velocity_error,f.rv_validity_flag.astype(int),
                 f.outlier_status,f.rv_assumed_sb2.astype(float)][t.argsort()]

def covariance(v,x,floor=5,cut=False):
    y=v[:,1]
    ok=np.isfinite(y+v[:,2])&(v[:,2]>0)&(v[:,3]==1)
    if cut:ok&=v[:,4]==0
    if sum(ok)<4:return np.full(8,np.nan)
    w=1/(v[ok,2]**2+floor**2)
    y=y[ok]
    x=x[ok]
    t=v[ok,0]
    g=np.unique(np.floor(t/90),return_inverse=True)[1].ravel()
    x0=x-np.average(x,weights=w)
    y0=y-np.average(y,weights=w)
    s=w*x0/(x0@(w*x0))
    beta=s@y0
    r=y0-beta*x0
    jack=[]
    for j in np.unique(g):
        sub=g!=j
        a=x[sub]-np.average(x[sub],weights=w[sub])
        jack.append((w[sub]*a)@y[sub]/(a@(w[sub]*a)))
    sigma=max(1/np.sqrt(x0@(w*x0)),np.std(jack)*np.sqrt(len(jack)-1))
    return np.array([len(x),len(jack),beta,sigma,np.sum(w*y0**2),np.sum(w*r**2),np.sum(w*(y0-x0)**2),np.average(y-beta*x,weights=w)])

def projections(k,rv,ast,coef):
    t=np.r_[rv[:,0],ast[:,0]]
    states=predict(k,end=t.max()+5,sample=t-shift(t,k,coef))
    n=len(rv)
    return states[:n,:2],states[n:,2:]

if __name__=="__main__":
    from positions import get, IDS
    from sky import transit
    from obtain import CACHE
    a=get(list(IDS.values()))
    v=get(list(IDS.values()),"EPOCH_PARAMETERS_RVS_SINGLE")
    for k,s in IDS.items():
        data=series(v[v.source_id==s])
        print(k,len(data),np.unique(data[:,4],return_counts=True),flush=True)
        pos=transit(a[a.source_id==s])
        x,h=projections(k,data,pos,np.load(CACHE/f"coef{k}.npy"))
        np.savez(CACHE/f"link{k}",v=data,a=pos,rv=x,sky=h)
        for floor,cut in [(5,False),(10,False),(5,True)]:
            print(np.round(covariance(data,x.sum(axis=1),floor,cut),3),flush=True)
