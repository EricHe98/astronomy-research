"""Exploratory higher cross terms and the ability to separate the pointing cadence."""
from shapes import *
from clockfit import pair


def cadence(name,source=LEAD,frequencies=None):
    t,_,_,(f,g)=extract(name,source)
    if frequencies is not None:
        f,g=frequencies
    t=t-t.mean()
    with np.load(path(source,name)) as z:
        k=np.flatnonzero(z["role"]=="target").item()
        step=np.flatnonzero(np.isfinite(z["mag"][:,k]))
    obs=read("visits")
    info=obs[obs.date==name].sort_values("step").iloc[step]
    rows=[]
    for length in [36,108]:
        for freq in [f,g,g-f,g+f,2*f+g]:
            a=pair(t,freq)
            b=np.column_stack([np.ones(len(t)),t,terms(info)])
            ids=step%length
            x=np.column_stack([b]+[ids==j for j in range(1,length)])
            q=a-x@np.linalg.lstsq(x,a,rcond=1.e-9)[0]
            u=np.linalg.svd(q,compute_uv=False)/np.sqrt(len(t)/2)
            hz=1/np.median(np.diff(t)/np.diff(step))/length
            cycle=(step[-1]-step[0])/((t[-1]-t[0])*length)
            rows.append(dict(visit=name,n=len(t),period_scans=length,frequency=freq,
                             cadence=cycle,median_cadence=hz,weak=u.min(),strong=u.max()))
    return rows


def run(which):
    rows=[]
    for name in (["OGLE-IV","OGLE-II"] if which=="ground" else [which]):
        for policy in ["formal","equal"]+(["jitter"] if which!="ground" else [])+(["cycle"] if name=="late" else []):
            q,_=model(name,"third_order",policy)
            rows.extend(q)
    p=pd.DataFrame(rows)
    save(p,"cross_terms_"+which)
    print(p[p.component.isin(["2f+g","sum","difference"])][
          ["data","weight","component","amplitude","error","score"]].round(5).to_string(index=False))
    if which!="ground":
        d=pd.DataFrame(cadence(which))
        save(d,"cadence_"+which)
        print(d.round(4).to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("data",choices=["ground","early","late"])
    run(p.parse_args().data)
