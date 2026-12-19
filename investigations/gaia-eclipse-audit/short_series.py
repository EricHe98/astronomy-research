"""G sensitivity on the short-period OGLE set with independently folded I curves."""
from types import SimpleNamespace
import argparse
from catalogues import CACHE,read,save,pd,np
from gaia_download import one,data
from optical import assess,prepare_epochs,width


def retrieve():
    folder=CACHE/"short-epochs"
    folder.mkdir(exist_ok=True,parents=True)
    q=read("short_links").query("has_series and not in_original").sort_values("dr4")
    pieces=[]
    rows=[]
    for group in np.array_split(np.arange(len(q)),int(np.ceil(len(q)/4))):
        t=q.iloc[group]
        d,name,digest=one(t,folder)
        pieces.append(d)
        for a in t.itertuples():
            rows.append(dict(ogle=a.ogle,dr4=a.dr4,batch=name,sha256=digest,
                             n=sum(d.source_id==a.dr4)))
        print(len(rows),"of",len(q),flush=True)
    save(pd.DataFrame(rows),"short_files")
    return pd.concat(pieces,ignore_index=True).rename(columns={"source_id":"dr4"})


def waveform(a,phase):
    return np.interp(phase,(np.arange(64)+.5)/64,a.curve,period=1.)


def fit(a):
    key=("III_" if a.survey=="III" else "I-")+a.ogle+".dat"
    d=np.loadtxt(CACHE/key,ndmin=2)[:,:3]
    t,y,e=d[np.isfinite(d).all(axis=1)&(d[:,2]>0)].T
    index=np.floor(64*(((t-t.min())/a.P)%1)).astype(int)
    count=np.bincount(index,minlength=64)
    shape=np.array([np.median(y[index==j]) if count[j] else np.nan for j in range(64)])
    model=SimpleNamespace(source_id=a.dr4 if a.has_series else a.ogle.split("-")[-1],
                          curve=shape,frequency=1/a.P,frequency_error=0.,reference_time=0.,
                          status="retrieve" if a.has_series else "unlinked")
    model.width=width(waveform(model,np.arange(4096)/4096))
    return model,count.min(),np.ptp(t)/a.P


def main(fetch):
    d=retrieve()
    if fetch:
        return
    q=read("short_links")
    reuse=q[q.has_series & q.in_original]
    old=data()
    series=prepare_epochs(pd.concat([d,old[old.dr4.isin(reuse.dr4)]],ignore_index=True))
    assert set(series.dr4)==set(q[q.has_series].dr4)
    rows=[]
    for a in q.itertuples():
        m,n,span=fit(a)
        r,_=assess(m,series[series.dr4.eq(a.dr4)],"main",waveform)
        r.pop("source_id")
        valid=n>=5 and span>=20
        r.update(ogle=a.ogle,min_bin=n,cycles=span,trained=valid,
                 measurable=r["measurable"] and valid,mismatch=r["mismatch"] and valid)
        if not valid:
            r["losses"]=r["losses"]+"|training"
        rows.append(r)
    x=q.merge(pd.DataFrame(rows),on="ogle",validate="one_to_one")
    save(x,"short_check")
    print(x.groupby("positive")[["trained","has_series","measurable","mismatch"]].sum())
    print(x.groupby(pd.cut(x.phot_g_mean_mag,[0,18,18.5,19,19.5,30]),observed=True)[
          ["trained","has_series","measurable","mismatch"]].sum())


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--fetch",action="store_true")
    main(p.parse_args().fetch)
