"""Cadence, parity and null checks on the OGLE data, without Roman pixels."""
from profiles import *
from scipy.optimize import minimize_scalar


def split_cycles(data):
    epoch = np.rint((data[:,0]-E)/P-.5*(abs(data[:,1])>.25)).astype(int)
    return [pair(data[epoch%2==i]) for i in (0,1)]


def aliases(data):
    # Fit a flexible folded profile at each specified frequency using half
    # the observing nights, then score on the other half. Repeat in reverse.
    t,p,f,s = data.T
    _,idx = np.unique(np.floor(t),return_inverse=True)
    ix = np.random.default_rng(1776).permutation(max(idx)+1)[idx]%2
    rates = {"nominal":1/P,"half_period":2/P,"double_period":.5/P}
    for k,rate in (("solar",1.),("sidereal",1.00273791),("annual",1/365.25)):
        for sign in (-1,1):
            rates[k+str(sign)] = abs(1/P+sign*rate)
            if k!="annual":
                rates["second_harmonic_"+k+str(sign)] = abs(2/P+sign*rate)/2
    table = {}
    for tag,w in rates.items():
        x = wrap((t-E)*w)
        residual = np.zeros(len(t))
        for j in (0,1):
            train = ix==j
            h = 20 if tag=="double_period" else 10
            a = template(x[train],f[train],s[train],h)
            residual[~train] = f[~train]-shape(x[~train],a)
        table[tag] = dict(period=1/w,med_absolute=float(np.median(abs(residual))),
                          clipped_rms=float(np.mean(np.minimum(residual**2,.4**2))**.5))
    return table


def timing_by_level(data):
    # For each eclipse find crossings on both flanks of three fixed levels
    # using binned fluxes only. Bins are 0.01 cycles wide and require 3 samples.
    result = []
    for j in (0,1):
        x = wrap(data[:,1]-.5*j)
        f = data[:,2]
        grid = np.arange(-12,13)*.01
        binned = [(v,float(np.median(f[abs(x-v)<.005]))) for v in grid if (abs(x-v)<.005).sum()>=3]
        u,y = np.array(binned).T
        mid = np.argmin(y)
        low = y[mid]
        high = np.median(f[(abs(x)>.095)&(abs(x)<.13)])
        centers = []
        for level in (.30,.50,.70):
            flux = high-(high-low)*level
            left,right = np.where(y[:mid]>=flux)[0],np.where(y[mid+1:]>=flux)[0]
            if len(left)==0 or len(right)==0:
                centers.append(None)
                continue
            ia,ib = left[-1],mid+1+right[0]
            def interp(i,k):
                return u[i]+(flux-y[i])*(u[k]-u[i])/(y[k]-y[i])
            centers.append(.5*(interp(ia,ia+1)+interp(ib,ib-1)))
        result.append(dict(n_bins=len(y),centers=centers))
    return dict(events=result,D=[b-a if a is not None and b is not None else None
                                for a,b in zip(result[0]["centers"],result[1]["centers"])])


def common_clock(data,fit,constant):
    # Construct a fixed-separation null, allowing a different shared
    # displacement in each observed season. Keep the shape of each eclipse.
    t,p,f,s = data.T
    year = np.floor((t-2455300)/365.25)
    e = (abs(p)>.25).astype(int)
    x = wrap(p-.5*e)
    def model(offset):
        light = np.zeros(len(data))
        for j in (0,1):
            params = fit["fits"][j]["params"].copy()
            params[0] = offset+(j-.5)*constant
            light[e==j] = curve(x[e==j],params)
        return light
    prediction = np.zeros(len(data))
    for yr in np.unique(year):
        group = year==yr
        use = group&(abs(x)<.13)
        def objective(v):
            z = ((model(v)-f)/s)[use]
            return np.sum(np.sqrt(1+(z/2.)**2)-1)
        best = minimize_scalar(objective,bounds=(-.035,.035),method="bounded")
        prediction[group] = model(best.x)[group]
    # Use residuals from the unrestricted two-center fit. One random sign
    # per observed night preserves correlated residuals within that night.
    free = np.zeros(len(data))
    for j in (0,1):
        free[e==j] = curve(x[e==j],fit["fits"][j]["params"])
    return prediction, f-free, np.unique(np.floor(t),return_inverse=True)[1]


def wild(data,constant,n,rng):
    a = pair(data)
    null,resid,night = common_clock(data,a,constant)
    results = []
    for _ in range(n):
        sim = data.copy()
        sim[:,2] = null+resid*rng.choice([-1,1],size=max(night)+1)[night]
        r = pair(sim)
        if r:
            results.append(r["D"])
    return np.array(results)


def null_tests(groups,n):
    rng = np.random.default_rng(271828)
    results = []
    for d in (0.,.02):
        a,b = [wild(groups[i],d,n,rng) for i in (0,3)]
        end = min(len(a),len(b))
        diff = b[:end]-a[:end]
        observed = pair(groups[3])["D"]-pair(groups[0])["D"]
        results.append(dict(fixed_D=d,draws=n,usable=end,observed=observed,
                            equal_or_larger=int(np.sum(abs(diff)>=abs(observed))),
                            simulated_change=np.percentile(diff,[.5,2.5,50,97.5,99.5]).tolist(),
                            extreme=np.max(abs(diff))))
        print(results[-1],flush=True)
    return results


def main(n=500):
    data = optical("I")
    g = np.searchsorted(CUTS,data[:,0])
    groups = [data[g==i] for i in range(4)]
    out = dict(aliases=aliases(data),epochs=[])
    print("Aliases",[(k,round(v["clipped_rms"],4)) for k,v in out["aliases"].items()],flush=True)
    for i,a in enumerate(groups):
        year = np.floor((a[:,0]-2455300)/365.25).astype(int)
        omit = {}
        for y in np.unique(year):
            r = pair(a[year!=y])
            omit[str(y)] = None if r is None else r["D"]
        parts = split_cycles(a)
        w = a.copy()
        w[:,3] = np.median(a[:,3])
        rec = dict(parity=parts,season_omitted=omit,crossings=timing_by_level(a),
                   equal_weight=pair(w)["D"])
        out["epochs"].append(rec)
        print("I",i,"omissions",omit,"crossing D",rec["crossings"]["D"],
              "equal weight",rec["equal_weight"],flush=True)
    out["null"] = null_tests(groups,n)
    save("diagnostics.json",out)


if __name__=="__main__":
    main()
