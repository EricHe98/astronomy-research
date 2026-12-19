"""Blind comparison of Gaia DR3 models with post-DR3 Gaia DR4 FoV observations."""
import re
from astropy.time import Time
from catalogues import pd,np,read,save
from gaia_download import data,correction
from models import curve

CUT = Time("2017-06-01T00:00:00",scale="tcb").jd-2455197.5
OLD_END = Time("2017-05-29T00:00:00",scale="tcb").jd-2455197.5


def width(y):
    return np.ptp(np.quantile(y,[.1,.9])) if len(y)>1 else np.nan


def blocks(t,y,days,seed,draws=2000):
    # Exact linear percentiles of the pooled replicates, using the
    # multiplicities of each whole block instead of padding with NaN.
    if not len(y):
        return 0,np.nan,np.nan
    order=np.argsort(y)
    a=y[order]
    groups,ix=np.unique(np.floor((t[order]-CUT)/days),return_inverse=True)
    n=len(groups)
    if n<(6 if days==90 else 4):
        return n,np.nan,np.nan
    rng=np.random.default_rng(seed)
    selections=rng.integers(0,n,size=(draws,n))
    counts=(selections[:,:,None]==np.arange(n)).sum(axis=1)
    totals=np.cumsum(counts[:,ix],axis=1)
    def q(p):
        pos=p*(totals[:,-1]-1)
        left=(totals<=np.floor(pos)[:,None]).sum(axis=1)
        right=(totals<=np.ceil(pos)[:,None]).sum(axis=1)
        return a[left]+(a[right]-a[left])*(pos-np.floor(pos))
    lo,hi=np.quantile(q(.9)-q(.1),[.025,.975])
    return n,lo,hi


def predict(a,t,waveform=curve):
    values=[]
    if len(t)<2:
        return values
    for k in (-2,-1,0,1,2):
        freq=a.frequency+k*a.frequency_error
        p=(t-a.reference_time)*freq
        phase=(p[None,:]+np.arange(128)[:,None]/128)%1.
        y=waveform(a,phase)
        spread=np.ptp(np.quantile(y,[.1,.9],axis=1),axis=0)
        low,med,high=np.quantile(spread,[.05,.5,.95])
        values.append(dict(delta=k,p05=low,p50=med,p95=high,
                           minimum=spread.min(),nominal_phase=spread[0],maximum=spread.max()))
    return values


def flagged(s):
    a=re.findall(r"-?\d+",str(s))
    if len(a)!=12:
        return np.nan
    return sum(bool(int(k)&192) for k in a[1:10])


def load_epochs():
    return prepare_epochs(data())


def prepare_epochs(d):
    c=correction()
    assert d.transit_id.str.fullmatch("[0-9]+").all()
    d=d.drop_duplicates()
    assert not d.duplicated(["dr4","transit_id"]).any()
    assert d.g_n_obs.between(0,9).all()
    d["numeric"]=(np.isfinite(d[["g_obs_time","g_flux","g_flux_error","g_mag"]]).all(axis=1)
                  & d.g_flux.gt(0) & d.g_flux_error.gt(0))
    d["main"]=d.numeric & d.g_n_obs.gt(0)
    d["flag_count"]=d.phot_ccd_proc_flags.map(flagged)
    d["strict"]=d.main & d.g_n_obs.ge(5) & d.flag_count.lt(5)
    d["multi"]=(d.transit_proc_flags.fillna(0).astype(int)&15).isin([1,2,3])
    extra=np.interp(d.g_mag,c.gfov_mag,c.AdditionalFluxError)
    fac=(2.5/np.log(10))/d.g_flux.where(d.numeric)
    d["formal"]=fac*d.g_flux_error
    d["sigma"]=fac*np.hypot(d.g_flux_error,extra)
    d["new"]=d.g_obs_time.ge(CUT)
    d["old"]=d.g_obs_time.lt(OLD_END)
    return d.sort_values(["dr4","g_obs_time","transit_id"])


def assess(a,x,method,waveform=curve):
    old=x[x.old & x[method]]
    z=x[x.new & x[method]]
    num=int((x.new & x.numeric).sum())
    t=z.g_obs_time.to_numpy()
    y=z.g_mag.to_numpy()
    row=dict(source_id=a.source_id,method=method,total=len(x),untimed=x.g_obs_time.isna().sum(),
             past_n=len(old),past_width=width(old.g_mag),past_sigma=old.sigma.median(),
             buffer=(~x.old & ~x.new & x.g_obs_time.notna()).sum(),
             new_n=x.new.sum(),numeric=num,used=len(z),multi_ipd=z.multi.sum(),
             flagged_majority=z.flag_count.ge(5).sum(),missing_flags=z.flag_count.isna().sum(),
             formal=z.formal.median(),error=z.sigma.median(),med_G=z.g_mag.median(),
             observed=width(y),model=a.width)
    expected=predict(a,t,waveform)
    for r in expected:
        r.update(source_id=a.source_id,method=method)
    floor=min((r["p05"] for r in expected),default=np.nan)
    upper=[row["observed"]]
    for days in [90,45,180]:
        n,lo,hi=blocks(t,y,days,1018+int(a.source_id[-6:]))
        row.update({f"blocks{days}":n,f"lo{days}":lo,f"hi{days}":hi})
        if np.isfinite(hi):
            upper.append(hi)
    limit=max(upper)+.01
    conditions=dict(link=a.status=="retrieve",epochs=len(t)>=30,retention=len(t)>=.80*num and num>0,
                    time_blocks=row["blocks90"]>=6,coverage=floor>=.70*a.width,
                    noise=floor>=4*row["error"])
    measurable=all(conditions.values())
    row.update(conditions)
    row.update(expected=floor,upper=limit,threshold=.75*floor,measurable=measurable,
               mismatch=measurable and limit<.75*floor,
               losses="|".join(k for k,v in conditions.items() if not v) or "none")
    return row,expected


def main():
    data=load_epochs()
    targets=read("targets")
    names=["source_id","dr4","status","unreliable_g_photometry"]
    q=targets.merge(read("links")[names],on="source_id",validate="one_to_one")
    z=q.merge(read("target_models"),on="source_id",validate="one_to_one",suffixes=("_target",""))
    groups=dict(list(data.groupby("dr4")))
    allrows,expectations=[],[]
    for a in z.itertuples():
        d=groups.get(a.dr4,data.iloc[:0])
        for method in ["main","numeric","strict"]:
            row,grid=assess(a,d,method)
            allrows.append(row)
            expectations.extend(grid)
    f=pd.DataFrame(allrows)
    g=q.merge(f[f.method=="main"],on="source_id",validate="one_to_one")
    assert len(g)==294
    save(g,"gaia")
    save(f,"gaia_checks")
    save(pd.DataFrame(expectations),"phase_grid")
    for k in ["test_box","unmatched","primary","known","positive"]:
        a=g[g[k]]
        print(k,len(a),a[["link","epochs","retention","time_blocks","coverage","noise","measurable","mismatch"]].sum().to_dict())
    print(g[g.primary][["past_width","used","error","observed","upper","expected","model"]].describe().round(4))


if __name__=="__main__":
    main()
