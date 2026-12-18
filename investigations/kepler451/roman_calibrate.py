"""Visit-level Roman photometry with a predeclared stop before opening the target."""
import json
import sys
import numpy as np
import pandas as pd

from preflight import HERE,CACHE,STAR,save
from roman_frames import DIR,stars

Y,X=np.indices((53,53))


def weights(x,y):
    r=np.hypot(X-x,Y-y)
    near=np.minimum.reduce([abs(r-a) for a in [5,10,16]])<.75
    samples=(np.arange(12)+.5)/12-.5
    u,v=np.meshgrid(samples,samples)
    sub=np.hypot((X[near]-x)[:,None]+u.ravel(),(Y[near]-y)[:,None]+v.ravel())
    for lo,hi in [(5,10),(10,16)]:
        w=((r>=lo)&(r<hi)).astype(float)
        w[near]=np.mean((sub>=lo)&(sub<hi),axis=1)
        yield lo,w


def collect(band,tag,limit=.90,masks=None):
    h=pd.read_csv(HERE/"windows.csv")
    out=[]
    for r in h[h.optical_element==band].itertuples():
        with np.load(DIR/(r.fileSetName+"_"+tag+".npz")) as f:
            item=json.loads(str(f["entry"]))
            data=f["data"]
            dq=f["dq"]
        for k,x,y,a,q in zip(item["stars"],item["x"],item["y"],data,dq):
            rad=np.hypot(X-x,Y-y)
            ok=np.isfinite(a)&((q&3)==0)
            if masks is not None:
                ok&=masks[r.fileSetName]
            local=ok&(rad>18)&(rad<=25)
            sky=np.median(a[local])
            scat=1.4826*np.median(abs(a[local]-sky))
            for lo,w in weights(x,y):
                m=w*ok
                area=m.sum()
                frac=area/w.sum()
                strength=(m[ok]@(a[ok]-sky))/max(area,.00001)
                good=bool(frac>=limit and local.sum()>=700 and strength>0)
                out.append(dict(source=k,file=r.fileSetName,block=r.block,phase=r.phase,out=r.out,ring=lo,
                      usable=good,coverage=frac,sky=sky,noise=scat,rate=strength,
                      sat_core=int(((rad<5)&((q&2)!=0)).sum()),sat_ring=int(((w>0)&((q&2)!=0)).sum())))
    return pd.DataFrame(out)


def calibrate(a,ordinary=None):
    rows=[]
    for ring,d in a.groupby("ring"):
        x=d.pivot(index="file",columns="source",values="rate").where(
                    d.pivot(index="file",columns="source",values="usable"))
        norm=x.median()
        if ordinary is None:
            common=(x/norm).drop(columns=[STAR],errors="ignore")
        else:
            o=ordinary[ordinary.ring==ring]
            base=o.pivot(index="file",columns="source",values="rate").where(
                    o.pivot(index="file",columns="source",values="usable"))
            common=base/base.median()
        x=x/norm
        for col in x:
            peers=common.drop(columns=[col],errors="ignore")
            ref=peers.median(axis=1).where(peers.count(axis=1)>=9)
            t=d[d.source==col].copy()
            t["ref"]=t.file.map(ref)
            t["relative"]=t.file.map(x[col]/ref)
            rows.append(t)
    return pd.concat(rows,ignore_index=True)


def visits(d):
    rows=[]
    for (k,ring,b),t in d.groupby(["source","ring","block"]):
        z=t[t.out&t.relative.notna()]
        rows.append(dict(source=k,ring=ring,block=b,frames=len(t),n=len(z),outside=int(t.out.sum()),
                 phase=z.phase.mean(),model=-.5*np.cos(2*np.pi*z.phase).mean(),
                 rate=z.relative.median() if len(z)>=2 else np.nan))
    return pd.DataFrame(rows)


def slopes(z):
    result=[]
    for (k,ring),t in z.groupby(["source","ring"]):
        good=t.dropna(subset=["rate"])
        r=dict(source=k,ring=ring,blocks=len(good))
        if len(good)>=7:
            y=good.rate.to_numpy()
            x=good.model.to_numpy()
            alpha,beta=np.linalg.lstsq(np.column_stack([np.ones(len(x)),x]),y,rcond=None)[0]
            r.update(amplitude=beta/alpha,scatter=np.std(y,ddof=1)/np.mean(y),
                     mad=1.4826*np.median(abs(y-np.median(y)))/np.median(y))
        result.append(r)
    return pd.DataFrame(result)


def execute(band,target):
    a=collect(band,"controls")
    if target:
        a=pd.concat([a,collect(band,"target")],ignore_index=True)
    d=calibrate(a)
    z=visits(d)
    r=slopes(z)
    save(d,band+"_photometry")
    save(z,band+"_visits")
    save(r,band+"_slopes")
    result={}
    for ring in [5,10]:
        b=r[(r.ring==ring)&(r.source!=STAR)&(r.blocks>=7)]
        n=len(b)
        scatter=b.scatter.median() if n else None
        p90=b.amplitude.abs().quantile(.9) if n else None
        result[str(ring)]=dict(n=n,median_visit_scatter=scatter,p90_abs_amplitude=p90,
            passed=bool(n>=10 and scatter<.02 and p90<.04))
    result["pass"]=result["5"]["passed"]
    (HERE/(band+"_calibration.json")).write_text(json.dumps(result,indent=2)+"\n")
    print(band,result)
    if target:
        print(r[r.source==STAR].to_string(index=False))


if __name__=="__main__":
    execute(sys.argv[1] if len(sys.argv)>1 else "F213","--target" in sys.argv)
