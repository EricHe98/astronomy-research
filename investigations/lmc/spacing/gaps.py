"""Post-test sensitivity to missing ingress points and unequal wings."""
import json
import numpy as np
from profiles import HERE,E,P,pair,curve,wrap,save
from asymmetry import test


def read(name):
    return json.loads((HERE/(name+".json")).read_text())


def observed(radius):
    a = read("photometry")
    t,p = np.array(a["time"]),np.array(a["phase"])
    f = np.asarray(a["apertures"][radius]["flux"],float)[:,0]
    return np.column_stack([t,p,f,np.full(len(t),.01)])[np.isfinite(f)]


def combined(data,radius):
    groups = [data]
    for stage,table in (("late","validation"),("extra","extra")):
        t = np.array([z["hjd"][0] for z in read("../frames_"+stage)])
        r = read("../"+table)["primary"]
        p = np.array(r["phase"])[:,0]
        f = np.asarray(r["radii"][radius]["light"],float)[:,0]
        f /= np.nanmedian(f[(abs(p)>.17)&(abs(p)<.33)])
        groups.append(np.column_stack([t,p,f,np.full(len(t),.01)])[np.isfinite(f)])
    full = np.concatenate(groups)
    assert len(set(full[:,0]))==len(full)
    return full[np.argsort(full[:,0])]


def audit(data):
    z = pair(data)
    results = []
    for j,fit in enumerate(z["fits"]):
        x = wrap(data[:,1]-.5*j)
        c = fit["params"][0]
        y = (x-c)*1440*P
        cycle = np.rint((data[abs(x)<.13,0].mean()-E)/P-.5*j)
        results.append(dict(hjd=E+(cycle+.5*j+c)*P,before=max(y[y<0]),after=min(y[y>0])))
    return dict(n=len(data),centers=results,**test(data))


def null(data,n=500):
    # Preserve each fitted width, depth and the observed times. Recenter
    # onto a common shift. Add residuals with random signs in blocks.
    t,p,f,s = data.T
    z = pair(data)
    base = np.empty(len(t))
    residual = np.empty(len(t))
    mean = np.mean(z["centers"])
    for j,fit in enumerate(z["fits"]):
        sel = (abs(p)>.25)==j
        x = wrap(p[sel]-.5*j)
        params = fit["params"].copy()
        residual[sel] = f[sel]-curve(x,params)
        params[0] = mean
        base[sel] = curve(x,params)
    rng = np.random.default_rng(3170603)
    simulated = []
    for _ in range(n):
        starts = rng.integers(0,3)
        signs = np.repeat(rng.choice([-1,1],size=len(t)//3+2),3)[starts:starts+len(t)]
        trial = data.copy()
        trial[:,2] = base+residual*signs
        fit = pair(trial)
        if fit:
            simulated.append(fit["D"])
    return dict(usable=len(simulated),trials=n,extreme=max(abs(np.array(simulated))),
                quantiles=np.percentile(simulated,[2.5,50,97.5]).tolist(),
                as_large=int(np.sum(abs(np.array(simulated))>=abs(z["D"]))))


def main():
    out = {}
    for radius in ("1.5","2.1"):
        d = observed(radius)
        out[radius] = dict(reserved=audit(d),pooled=audit(combined(d,radius)))
        for key,r in out[radius].items():
            print(radius,key,r["n"],np.round(np.array([r["symmetric"],r["asymmetric"]])*P*1440,2))
    out["zero_separation_offset"] = null(observed("1.5"))
    print(out["zero_separation_offset"])
    save("gaps.json",out)


if __name__=="__main__":
    main()
