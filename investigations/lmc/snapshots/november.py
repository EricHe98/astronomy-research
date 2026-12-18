"""Construct the matched F146 sample and the optical-only, detector-held-out prediction."""
from dataclasses import dataclass
import json

from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from census import HERE, RR, unit

iers.conf.auto_download=False
ARC=180*3600/np.pi
SEED=18122026
B=3000
LABELS=["primary","other_ab","primary_c","other_c"]


def parent():
    x=pd.read_csv(HERE/"optical_parent.csv")
    x["clean"]=(x.remark==0)&(x.formal_drift_cycles<.05)
    x["group"]=np.where(x["mode"]=="RRab",np.where(x.clean,LABELS[0],LABELS[1]),
                        np.where(x.clean,LABELS[2],LABELS[3]))
    return x


def match():
    x=parent()
    v=pd.read_parquet(RR/"variables.parquet",columns=["source_id","ra","dec","detector"])
    d,j=cKDTree(unit(v.ra,v.dec)).query(unit(x.ra,x.dec),k=2)
    x["sep_arcsec"]=d[:,0]*ARC
    x["source_id"]=v.source_id.to_numpy()[j[:,0]]
    x["sensor"]=v.detector.to_numpy()[j[:,0]]
    ok=x.sep_arcsec<=.35
    shared=x.source_id.where(ok).duplicated(keep=False)
    x["reason"]=np.select([~ok,d[:,1]*ARC<=.35,shared],["unmatched","multiple","shared"],default="matched")
    x.loc[~ok,["source_id","sensor"]]=""
    return x


def sun_delay(t):
    """Heliocentric correction, days, Earth proxy. t in MJD UTC."""
    times=Time(t,format="mjd",scale="utc")
    r=get_body_barycentric("earth",times)-get_body_barycentric("sun",times)
    return r.xyz.to_value("au").T*(499.004783836/86400)


def phase(row,t,delay):
    return ((t-50000+0.5+delay@unit(row.ra,row.dec)-row.maximum)/row.period)%1


def design(phi,amp):
    a=2*np.pi*phi[:,None]*np.arange(1,5)
    return amp*np.column_stack([np.cos(a),np.sin(a)])


def mag(relative):
    assert np.all(relative>0)
    return -2.5*np.log10(relative)


@dataclass
class Star:
    row: object
    gram: np.ndarray
    rhs: np.ndarray
    X: np.ndarray
    y: np.ndarray
    ybin: np.ndarray
    early: np.ndarray
    phi: np.ndarray
    fmean: float
    err: np.ndarray


def sample():
    x=match()
    v=pd.read_parquet(RR/"visits.parquet")
    lc=pd.read_parquet(RR/"lightcurves",filters=[("source_id","in",x.loc[x.reason=="matched","source_id"].tolist())])
    timeline=lc[["visit_id","mjd_utc_start"]].drop_duplicates().sort_values("mjd_utc_start")
    timeline=timeline.merge(v[["visit_id","exposure_time_s"]],on="visit_id",validate="one_to_one")
    assert len(timeline)==864
    t=timeline.mjd_utc_start.to_numpy()+timeline.exposure_time_s.to_numpy()/172800
    dt=sun_delay(t)
    assert np.sum(t<61370)==216
    groups=lc.groupby("source_id")
    stars=[]
    ledger=[]
    for r in x.itertuples():
        out=dict(ogle=r.ogle,group=r.group,source_id=r.source_id,sensor=r.sensor,sep=r.sep_arcsec,
                 reason=r.reason)
        ledger.append(out)
        if r.reason!="matched":
            continue
        l=groups.get_group(r.source_id)
        good=(~l.flagged)&(l.flux_njy>0)&(l.flux_err_njy>0)&np.isfinite(l.flux_njy)&np.isfinite(l.flux_err_njy)
        assert l.visit_id.is_unique
        g=l.loc[good].sort_values("mjd_utc_start")
        i=timeline.set_index("visit_id").index.get_indexer(g.visit_id)
        assert min(i,default=0)>=0
        ps=phase(r,t[i],dt[i])
        f=g.flux_njy.to_numpy(float)
        e=g.flux_err_njy.to_numpy(float)
        a=i<216
        b=np.flatnonzero(~a)
        b=b[ps[b].argsort()]
        gaps=np.diff(np.r_[ps[b],ps[b[0]]+1]) if len(b) else np.ones(1)
        out.update(raw=len(l),bad=int((~good).sum()),early=int(a.sum()),late=len(b),gap=gaps.max())
        fail=[s for s,c in [("early",a.sum()<150),("late",len(b)<500),("gap",gaps.max()>.05)] if c]
        if fail:
            out["reason"]="+".join(fail)
            continue
        weights=(gaps+np.roll(gaps,1))/2
        assert np.isclose(weights.sum(),1)
        mean=weights@f[b]
        bins=(ps[b]*20).astype(int)
        assert len(np.unique(bins))==20
        mean2=np.mean(np.bincount(bins,weights=f[b])/np.bincount(bins))
        X=design(ps[b],r.amplitude)
        A=X.T*weights
        stars.append(Star(r,A@X,A@(f[b]/mean-1),design(ps[a],r.amplitude),mag(f[a]/mean),
                          mag(f[a]/mean2),i[a],ps[a],mean,1.085736*e[a]/f[a]))
        out.update(reason="usable",mean_njy=mean,bin_minus_trap_mag=mag(mean2/mean))
    return stars,pd.DataFrame(ledger)


def model(stars,mode,omit=None):
    use=[s for s in stars if s.row.clean and s.row.mode==mode and s.row.sensor!=omit]
    return np.linalg.solve(sum(s.gram for s in use),sum(s.rhs for s in use))


def evaluate(stars):
    rows=[]
    for s in stars:
        r=s.row
        beta=model(stars,r.mode,r.sensor)
        p=mag(1+s.X@beta)
        flip=mag(1+design(s.phi+.5,r.amplitude)@beta)
        y=s.y
        err=y-p
        row=dict(ogle=r.ogle,group=r.group,detector=r.sensor,drift=r.formal_drift_cycles,
                 early=len(y),formal_mag_err=np.median(s.err),bias0=y.mean(),bias1=err.mean(),
                 tail0=np.mean(abs(10**(.2*y)-1)>.05),tail1=np.mean(abs(10**(.2*err)-1)>.05))
        for key,v in dict(raw=y,corrected=err,shifted=y-flip,binraw=s.ybin,bincorrected=s.ybin-p,
                          first0=y[s.early<108],first1=err[s.early<108],last0=y[s.early>=108],
                          last1=err[s.early>=108],minus0=y-.02,minus1=err-.02,
                          plus0=y+.02,plus1=err+.02).items():
            row[key]=np.mean(v*v)
        rows.append(row)
    return pd.DataFrame(rows)


def bootstrap(stars,mode):
    """Refit on each detector resample, excluding all copies of each held-out detector."""
    use=[s for s in stars if s.row.mode==mode and s.row.clean]
    det=sorted({s.row.sensor for s in use})
    blocks=[[s for s in use if s.row.sensor==k] for k in det]
    n=len(blocks)
    grams=np.array([sum(s.gram for s in g) for g in blocks])
    rhs=np.array([sum(s.rhs for s in g) for g in blocks])
    count=np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),size=B)
    count=np.vstack([count,np.ones((n,n))-np.eye(n),np.ones(n)])
    ng=count@np.array(list(map(len,blocks)))
    ms=np.zeros((len(count),5))
    for j,g in enumerate(blocks):
        c=count.copy()
        c[:,j]=0
        mat=(c@grams.reshape(n,-1)).reshape(-1,8,8)
        beta=np.linalg.solve(mat,(c@rhs)[...,None])[...,0]
        X=np.vstack([s.X for s in g])
        y=np.concatenate([s.y for s in g])
        w=np.concatenate([np.full(len(s.y),1/len(s.y)) for s in g])
        ms[:,0]+=count[:,j]*(w@y**2)
        ms[:,3]+=count[:,j]*(w@(abs(10**(.2*y)-1)>.05))
        for k in range(0,len(count),128):
            sl=slice(k,k+128)
            r=y[:,None]-mag(1+X@beta[sl].T)
            ms[sl,1]+=count[sl,j]*(w@(r*r))
            ms[sl,2]+=count[sl,j]*(w@r)
            ms[sl,4]+=count[sl,j]*(w@(abs(10**(.2*r)-1)>.05))
    ms/=ng[:,None]
    ms[:,:2]=np.sqrt(ms[:,:2])
    result=np.column_stack([ms,1-ms[:,1]/ms[:,0]])
    return dict(order=["raw","corrected","bias","tail0","tail1","gain"],fit=result[-1].tolist(),
                ci=np.percentile(result[:B],[2.5,97.5],axis=0).tolist(),
                delete={k:v.tolist() for k,v in zip(det,result[B:B+n])})


def summary(d):
    out=dict(stars=len(d),detectors=d.detector.nunique())
    for k in d.columns[5:]:
        out[k]=float(d[k].mean()) if k in ("formal_mag_err","bias0","bias1","tail0","tail1") else float(np.sqrt(d[k].mean()))
    out["gain"]=1-out["corrected"]/out["raw"]
    return out


def write(df,name):
    df.to_csv(HERE/name,index=False,float_format="%.10g",lineterminator="\n")


if __name__=="__main__":
    stars,ledger=sample()
    print(ledger.reason.value_counts().to_dict(),flush=True)
    write(ledger,"november_ledger.csv")
    table=evaluate(stars)
    write(table,"november_test.csv")
    results={k:summary(d) for k,d in table.groupby("group")}
    print({k:[d["stars"],d["detectors"],round(d["raw"],4),round(d["corrected"],4),
              round(d["gain"],3)] for k,d in results.items()},flush=True)
    results["per_detector"]={k:summary(d) for k,d in table[table.group=="primary"].groupby("detector")}
    results["drift"]={str(k):summary(d) for k,d in table[table.group=="primary"].groupby(
        pd.cut(table.drift,[0,.01,.02,.03,.05],include_lowest=True),observed=True)}
    for mode,label in [("RRab","primary"),("RRc","primary_c")]:
        results[mode]=dict(full=model(stars,mode).tolist(),bootstrap=bootstrap(stars,mode))
        u=results[mode]["bootstrap"]
        assert np.allclose(u["fit"],[results[label][k] for k in ["raw","corrected","bias1","tail0","tail1","gain"]])
        print(mode,np.round(u["fit"],5),np.round(u["ci"],5))
    (HERE/"november.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
