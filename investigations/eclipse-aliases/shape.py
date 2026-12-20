"""Exploratory waveform tests, kept separate from the two frozen measurements.

The stellar frequency is fixed for folds, including parity. Scans are a check
for an unexpected peak, never fed back into the score or epoch.
"""
from astropy.timeseries import LombScargle
from census import np,pd,save
from cutouts import read
from tess_fit import CACHEFIT,linear
from tess_rules import repeated_median,N
from hardware import geometry

REF=2500.
SEED=20261219
BINS=40


def epoch(t):
    phase=(np.arctan2(t.A_sine,t.A_cosine)/(2*np.pi)+(t.first_time-REF)*t["first"]+.5)%1
    origin=np.angle(np.exp(2j*np.pi*phase).mean())/(2*np.pi)
    mean=origin+np.median((phase-origin+.5)%1-.5)
    return REF+(mean%1)/t["first"].iloc[0]


def scan(t,y,a):
    v=LombScargle(t,y)
    f,p=v.autopower(minimum_frequency=.3,maximum_frequency=11.,samples_per_peak=10)
    i=p.argmax()
    other=np.ones(len(f),bool)
    for freq in [a.first,a.second]:
        for h in [.5,1.,1.5,2.,2.5,3.]:
            other &= abs(f-h*freq)>2/a.days
    j=np.argmax(np.where(other,p,-np.inf))
    return dict(strongest=f[i],power=p[i],A_within=abs(f[i]-a.first)<1/a.days,
                B_within=abs(f[i]-a.second)<1/a.days,other=f[j],other_power=p[j])


def pair(phi,mag,center,width):
    first=np.abs((phi-center+.5)%1-.5)<width
    second=np.abs((phi-center)%1-.5)<width
    return np.median(mag[first])-np.median(mag[second])


def one(a,t0):
    with np.load(CACHEFIT/f"{a.source_id}_{a.sector}.npz") as z:
        t=z["t"]
        corr=z["corrected"]
        center=z["center"]
    phi=((t-t0)*a.first/2)%1.
    trend=linear(t)
    y=center-trend @ (trend.T @ center)
    report=scan(t,corr,a)
    key=dict(ogle=a.ogle,sector=a.sector,detector=a.detector,year=a.year,epoch=t0)
    folded=[]
    for tag,f in [("A",a.first),("B",a.second)]:
        bins=np.floor(((t-t0)*f/2)%1.*BINS).astype(int)
        for b in range(BINS):
            sel=bins==b
            folded.append(dict(key,trial=tag,bin=b,phase=(b+.5)/BINS,n=sel.sum(),
                               value=np.median(corr[sel]),single=np.median(y[sel])))
    # Fit 1 through 6 cycles per proposed orbit simultaneously, keeping the trends.
    angles=phi[:,None]*2*np.pi*np.arange(1,7)
    x=np.column_stack((np.cos(angles),np.sin(angles)))
    x=x-trend @ (trend.T @ x)
    for label,data in [("ap",corr),("single",y)]:
        beta=np.linalg.lstsq(x,data,rcond=None)[0]
        for j in range(6):
            for part,b in [("cos",beta[j]),("sin",beta[6+j]),("amp",np.hypot(beta[j],beta[6+j]))]:
                report[f"{label}_{part}{j+1}"]=b
        for w in [.025,.05,.075]:
            for name,at in [("dip",0.),("crest",.25)]:
                report[f"{label}_{name}{round(w*1000)}"]=pair(phi,data,at,w)
    return dict(key,**report),folded


def ranges(t,fields):
    assert np.isfinite(t[fields].to_numpy()).all()
    rng=np.random.default_rng(SEED)
    out=[]
    for level in ["year","detector","sector"]:
        groups,ix=np.unique(t[level].to_numpy(),return_inverse=True)
        m=len(groups)
        weights=rng.multinomial(m,np.full(m,1/m),N)[:,ix]
        for col in fields:
            v=t[col].to_numpy()
            boot=repeated_median(v,weights)
            lo,hi=np.percentile(boot,[2.5,97.5])
            drops=[np.median(v[ix!=i]) for i in range(m)]
            out.append(dict(unit=level,count=m,stat=col,median=np.median(v),lo=lo,hi=hi,
                            smallest_drop=min(drops),largest_drop=max(drops)))
    return out


def main():
    u=geometry(read("sectors_pilot"))
    s=u[u.usable&u.full_on]
    results=[]
    bins=[]
    lim=[]
    folded=[]
    for name,t in s.groupby("ogle"):
        t0=epoch(t)
        r=[]
        for a in t.itertuples():
            z,b=one(a,t0)
            r.append(z)
            bins.extend(b)
        h=pd.DataFrame(r)
        results.extend(r)
        k=ranges(h,[c for c in h if c.startswith(("ap_","single_"))])
        lim.extend([dict(v,ogle=name) for v in k])
        w=pd.DataFrame(k)
        print(name,"A and B near highest",sum(h.A_within),sum(h.B_within),"of",len(h))
        sel=w.stat.isin(["ap_cos1","ap_sin1","ap_dip50","ap_crest50","single_dip50","ap_amp2"])
        print(w[sel].groupby("stat").agg({"median":"first","lo":"min","hi":"max"}).round(4).to_string())
    b=pd.DataFrame(bins)
    for (name,clock,j),d in b.groupby(["ogle","trial","bin"]):
        for tag in ["value","single"]:
            r=pd.DataFrame(ranges(d,[tag]))
            folded.append(dict(ogle=name,trial=clock,bin=j,phase=d.phase.iloc[0],n=d.n.sum(),sectors=len(d),
                               extraction=tag,value=r["median"].iloc[0],lo=r.lo.min(),hi=r.hi.max()))
    save(pd.DataFrame(results),"parity")
    save(pd.DataFrame(lim),"parity_ranges")
    save(b,"wave_sectors")
    save(pd.DataFrame(folded),"wave")


if __name__=="__main__":
    main()
