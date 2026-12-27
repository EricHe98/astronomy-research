"""Prospective scoring of the early Gaia visits conditional on late G shape."""
import json
from itertools import product
import numpy as np
import pandas as pd
from model import BASE, RATE, RATES, HERE, clock, basis


def nodes(o, k, size=7):
    u = np.array(o["grid"][k][0][:2])
    v, U = np.linalg.eigh(o["uncertainty"][k]["cov"])
    root = U[:,v>0] * np.sqrt(v[v>0])
    z,w = np.polynomial.hermite_e.hermegauss(size)
    for ix in product(range(size), repeat=root.shape[1]):
        yield u+root @ z[list(ix)], np.prod(w[list(ix)]/np.sqrt(2*np.pi))


def group(t):
    return np.cumsum(np.r_[0, np.diff(t)>1])


def predict(d, o, key, h=2, size=7, split=58119., floor=.15):
    t, y = d.t.to_numpy(),d.mag.to_numpy()
    err = np.hypot(d.magerr.to_numpy(),floor)
    late = t>=split
    assert late.sum()>=12 and (~late).sum()>=12
    t0,y0,s = t[~late],y[~late],err[~late]
    # Hold the entire pre-2018 block aside. Each quadrature node learns a new
    # G shape in the overlap. No early visit fits the phase, level or amplitude.
    curves, variances, weights, loglikes = [],[],[],[]
    for (x,q), weight in nodes(o,key,size):
        p = BASE+.001*x
        phase = clock(t,x,q)
        a = basis(phase,d.exptime.to_numpy(),p,h)
        X = a[late]/err[late,None]
        z = y[late]/err[late]
        u = np.linalg.lstsq(X,z,rcond=None)[0]
        cov = np.linalg.inv(X.T@X)*max(1,np.sum((z-X@u)**2)/(len(z)-len(u)))
        # Predictive uncertainty includes correlated shape errors for the full
        # vector, with a single mean and one pair of coefficients per harmonic.
        H = a[~late]
        pred = H@u
        V = H@cov@H.T + np.diag(s*s)
        loglikes.append(np.log(weight)-.5*(np.linalg.slogdet(V)[1]+
                                           (y0-pred)@np.linalg.solve(V,y0-pred)))
        weights.append(weight)
        variances.append(np.diag(V)-s*s)
        # Store a compact trig polynomial so a common phase scramble for the
        # two clocks can be scored without repeated fitting.
        cc = [np.full(len(H),u[0])]
        for k in range(1,h+1):
            i = 2*k-1
            cc.extend((H[:,i]*u[i]+H[:,i+1]*u[i+1],
                       H[:,i]*u[i+1]-H[:,i+1]*u[i]))
        curves.append(np.column_stack(cc))
    means = np.average(curves,axis=0,weights=weights)
    estimate = means[:,::2].sum(axis=1)
    mu = np.sum(np.asarray(curves)[:,:,::2],axis=2)
    sd = np.sqrt(np.average(variances+(mu-estimate)**2,axis=0,weights=weights))
    return means,estimate,sd,np.logaddexp.reduce(loglikes)


def gain(d,o,split=58119.,h=2,size=7,floor=.15,reps=4096):
    pred = {k:predict(d,o,k,h,size,split,floor) for k in RATES}
    a = d[d.t<split]
    e = np.hypot(a.magerr.to_numpy(),floor)
    b = group(a.t.to_numpy())
    w = 1/(e**2*np.bincount(b)[b])
    y = a.mag.to_numpy()
    loss = {k:w*(y-v[1])**2 for k,v in pred.items()}
    delta = loss["steady"] - loss["reported"]
    vals = {k:round(float(v.sum()),5) for k,v in loss.items()}
    out = dict(n_early=len(a), n_late=len(d)-len(a), n_groups=int(max(b)+1),
               score=vals,gain=float(delta.sum()),
               logratio=pred["reported"][3]-pred["steady"][3],
               scale_sensitivity={k:float(np.median(v[2])) for k,v in pred.items()})
    out["deletions"] = {str(j):delta[a.season.to_numpy()!=j].sum() for j in a.season.unique()}
    if reps:
        r = np.random.default_rng(1420).random((reps,max(b)+1))[:,b]
        shift = basis(r,0,BASE,h)
        def costs(k):
            ypred = np.einsum("ijk,jk->ij",shift,pred[k][0])
            return np.sum(w*(ypred-y)**2,axis=1)
        null = costs("steady")-costs("reported")
        out.update(beaten_by=int(sum(null>=delta.sum()-1e-9)),draws=reps,
                   null99=np.percentile(null,99))
    return out


def summary(d,o):
    for kw in [{},{"size":1},{"size":13},{"floor":.30},{"h":3},{"split":58204.}]:
        print(kw,json.dumps(gain(d,o,**kw),default=float),flush=True)


if __name__ == "__main__":
    d = pd.read_csv(HERE/"gaia.csv")
    o = json.loads((HERE/"forecast.json").read_text())
    summary(d,o)
