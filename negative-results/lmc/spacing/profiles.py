"""Independent local eclipse centers from previously seen light curves."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from coverage import CACHE
from timing import template,shape

NAME = "OGLE-LMC-ECL-31706"
EP = json.loads((HERE.parent/"catalog.json").read_text())["entries"][NAME]["current"]
P,E = EP["period"],EP["hjd"]
CUTS = [2456800.,2459450.,2460100.]


def save(name,data):
    (HERE/name).write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8")


def wrap(x):
    return (x+.5)%1-.5


def optical(band):
    t,m,s = np.loadtxt(CACHE/band/(NAME+".dat")).T
    valid = np.isfinite(t+m+s)&(s>0)&(s<.25)
    t,m,s = t[valid],m[valid],s[valid]
    f = 10**(-.4*(m-EP[band]))
    # Approximate flux errors, with a floor and bounded relative influence.
    err = np.clip(np.hypot(.4*np.log(10)*f*s,.015),.45*np.median(s),2*np.median(s))
    return np.column_stack([t,wrap((t-E)/P),f,err])


def curve(x,params):
    center,depth,width,beta,level,slope = params
    return level+slope*x-depth*np.exp(-.5*abs((x-center)/width)**beta)


def local(data,event,model="free",span=.13):
    x = wrap(data[:,1]-.5*event)
    use = abs(x)<span
    x,f,s = x[use],data[use,2],data[use,3]
    if len(x)<12 or min((x<-.015).sum(),(x>.015).sum())<3:
        return None
    b = np.median(f[abs(x)>.085]) if (abs(x)>.085).any() else np.max(f)
    init = [0.,np.clip(b-np.percentile(f,10),.06,.65),.035,2.,b,0.]
    lo = [-.055,.015,.014,1.25,b-.2,-1.25]
    hi = [.055,.85,.065,3.75,b+.2,1.25]
    n = 6 if model=="slope" else 5
    fixed = np.array(init)
    def expand(q):
        out = fixed.copy()
        out[:n] = q
        if model=="gaussian":
            out[3] = 2
        return out
    def residual(q):
        return (curve(x,expand(q))-f)/s
    def jac(q):
        c,d,w,k,_,_ = expand(q)
        u = (x-c)/w
        r = np.maximum(abs(u),1e-12)
        a = r**k
        y = np.exp(-.5*a)
        return np.column_stack([-.5*d*k*y*r**(k-1)*np.sign(u)/w,-y,-.5*d*k*y*a/w,
                                .5*d*y*a*np.log(r) if model!="gaussian" else np.zeros_like(y),
                                np.ones(len(x)),x])[:,:n]/s[:,None]
    fit = least_squares(residual,init[:n],bounds=(lo[:n],hi[:n]),jac=jac,loss="soft_l1",f_scale=2.)
    pars = expand(fit.x)
    if not fit.success or abs(pars[0])>.0549 or pars[1]<.016:
        return None
    return dict(n=len(x),params=pars.tolist(),mad=1.4826*np.median(abs(residual(fit.x)*s)),
                bounds=np.where(fit.active_mask!=0)[0].tolist())


def pair(data,model="free",span=.13):
    fits = [local(data,i,model,span) for i in range(2)]
    if any(z is None for z in fits):
        return None
    a,b = [z["params"][0] for z in fits]
    return dict(centers=[a,b],D=b-a,fits=fits)


def harmonic(data,h=10):
    t,p,f,s = data.T
    beta = template(p,-f,s,h)
    grid = np.linspace(-.055,.055,1101)
    centers = [grid[np.argmax(shape(grid+event,beta))] for event in (0.,.5)]
    return dict(centers=centers,D=centers[1]-centers[0])


def summarize(data):
    m = pair(data)
    if m is None:
        return None
    return dict(mid=float(np.median(data[:,0])),n=len(data),nights=len(set(np.floor(data[:,0]))),
                main=m,free_slope=pair(data,"slope"),gaussian=pair(data,"gaussian"),
                fourier=harmonic(data),narrow=pair(data,span=.10))


def bootstrap(data,n,rng):
    _,group = np.unique(np.floor(data[:,0]),return_inverse=True)
    rows = [np.where(group==i)[0] for i in range(group.max()+1)]
    draws = []
    for _ in range(n):
        select = rng.integers(0,len(rows),size=len(rows))
        result = pair(data[np.concatenate([rows[i] for i in select])])
        if result:
            draws.append([*result["centers"],result["D"]])
    return np.asarray(draws)


def intervals(z):
    return dict(valid=len(z),sd=np.std(z,axis=0,ddof=1).tolist(),
                quantiles=np.percentile(z,[2.5,50,97.5],axis=0).tolist())


def main(n=800):
    rng = np.random.default_rng(3170601)
    out = {}
    for band in ("I","V"):
        data = optical(band)
        groups = np.searchsorted(CUTS,data[:,0])
        results,boots = [],[]
        for i in range(4):
            use = data[groups==i]
            z = summarize(use)
            if z is not None:
                print(band,i,z["n"],"D, slope, Gaussian, Fourier, narrow",
                      [round(z[k]["D"],5) if z[k] else None for k in
                       ("main","free_slope","gaussian","fourier","narrow")],
                      "centers",np.round(z["main"]["centers"],5),flush=True)
                if band=="I":
                    sample = bootstrap(use,n,rng)
                    boots.append(sample)
                    z["bootstrap"] = intervals(sample)
                    print("sd",np.round(z["bootstrap"]["sd"],5),flush=True)
            results.append(z)
        out[band] = results
        if band=="I":
            end = min(len(boots[0]),len(boots[3]))
            change = boots[3][:end]-boots[0][:end]
            point = results[3]["main"]["D"]-results[0]["main"]["D"]
            out["late_minus_early"] = dict(point=point,bootstrap=intervals(change),
                                             standardized=point/change[:,2].std(ddof=1))
            print(out["late_minus_early"],flush=True)
    save("profiles.json",out)


if __name__=="__main__":
    main()
