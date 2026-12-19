"""Freeze period-screening scores for both regions before opening period labels."""
from astropy.time import Time
import re
from epochs import read,correction
from assemble import all_data
from census import CACHE,np,pd,save
from models import curve

START=Time("2017-06-01T00:00:00",scale="tcb").jd-2455197.5
END=Time("2017-05-29T00:00:00",scale="tcb").jd-2455197.5
SCALE=2.5/np.log(10)


def flagged(v):
    fields=re.findall(r"-?\d+",str(v))
    return sum(bool(int(k)&192) for k in fields[1:10]) if len(fields)==12 else np.nan


def original(d):
    assert d.variability_flag_g_reject.isin([True,False]).all()
    assert d.n_ccd.between(0,9).all() and d.af_reject.between(0,9).all()
    numeric=np.isfinite(d[["g_transit_time","g_transit_flux","g_transit_flux_error","g_transit_mag"]]).all(axis=1)
    d["numeric"]=numeric&d.g_transit_flux.gt(0)&d.g_transit_flux_error.gt(0)
    d["main"]=d.numeric&~d.variability_flag_g_reject
    # Sensitivity to a stringent CCD cut, using the actual bulk flags in each release.
    d["strict"]=d.main&d.n_ccd.ge(5)&d.af_reject.lt(5)
    d["sigma3"]=SCALE*d.g_transit_flux_error/d.g_transit_flux.where(d.numeric)
    assert d.loc[d.numeric,"g_transit_time"].max()<START
    return d.sort_values(["source_id","g_transit_time","transit_id"])


def recent(d,c):
    assert d.g_n_obs.between(0,9).all()
    numeric=np.isfinite(d[["g_obs_time","g_flux","g_flux_error","g_mag"]]).all(axis=1)
    d["numeric"]=numeric&d.g_flux.gt(0)&d.g_flux_error.gt(0)
    d["main"]=d.numeric&d.g_n_obs.gt(0)
    d["flag_count"]=d.phot_ccd_proc_flags.map(flagged)
    d["strict"]=d.main&d.g_n_obs.ge(5)&d.flag_count.lt(5)
    extra=np.interp(d.g_mag,c.gfov_mag,c.AdditionalFluxError)
    d["formal"]=SCALE*d.g_flux_error/d.g_flux.where(d.numeric)
    d["sigma"]=SCALE*np.hypot(d.g_flux_error,extra)/d.g_flux.where(d.numeric)
    d["old"]=d.g_obs_time.lt(END)
    d["new"]=d.g_obs_time.ge(START)
    return d.sort_values(["source_id","g_obs_time","transit_id"])


def visits():
    o=original(all_data(3))
    h=recent(all_data(4),correction()).rename(columns={"source_id":"dr4"})
    links=read("links")[["source_id","dr4"]].dropna()
    assert links.source_id.is_unique and links.dr4.is_unique
    h=h.merge(links,on="dr4",how="left",validate="many_to_one")
    assert h.source_id.notna().all()
    assert not h.loc[h.new,"transit_id"].isin(o.transit_id).any()
    p=o.merge(h[h.old],on=["source_id","transit_id"],suffixes=("3","4"),validate="one_to_one")
    p["dt"]=(p.g_transit_time-p.g_obs_time).abs()*86400.
    p["on_time"]=p.dt.le(60)
    return o,h,p


def model(a,t,k=0,phase=0.):
    return curve(a,((t-a.reference_time)*(a.frequency+k*a.frequency_error)+phase)%1)


def slope(x,y):
    if len(x)<2:
        return np.nan
    dx=x-x.mean()
    bot=dx@dx
    return dx@(y-y.mean())/bot if bot>1.e-12 else np.nan


def blocks(t,days=90):
    return np.unique(np.floor((t-START)/days)).size


def rms(x):
    return np.std(x) if len(x)>1 else np.nan


def score(a,o,h,p,rule,terms=None):
    m=h["new"].to_numpy()
    n_new=int(m.sum())
    numeric=int((m&h.numeric.to_numpy()).sum())
    take=m&h[rule].to_numpy()
    n_old=int(o[rule].sum())
    before=p[rule+"3"].to_numpy()&p[rule+"4"].to_numpy()
    pair=before&p.on_time.to_numpy()
    n=int(pair.sum())
    t=p.g_transit_time.to_numpy()[pair]
    x=model(a,t)
    y=p.g_transit_mag.to_numpy()[pair]
    z=p.g_mag.to_numpy()[pair]
    b3,b4=slope(x,y),slope(x,z)
    ratio=b4/b3 if np.isfinite(b3) and abs(b3)>1e-12 else np.nan
    u=h.g_obs_time.to_numpy()[take]
    g=h.g_mag.to_numpy()[take]
    expected=model(a,u)
    b=slope(expected,g)
    valid=int(take.sum())
    sigma=np.median(h.sigma.to_numpy()[take]) if valid else np.nan
    gross=np.median(h.formal.to_numpy()[take]) if valid else np.nan
    fraction=n/n_old if n_old else np.nan
    retained=valid/numeric if numeric else np.nan
    check=dict(link=len(h)>0,shared=n>=20,fraction=fraction>=.7,old_groups=blocks(t)>=4,
               old_rms=rms(x)>=a.uniform_rms*.5,baseline=b3>.25,ratio=np.isfinite(ratio))
    later=dict(link=len(h)>0,later=valid>=20,survival=retained>=.8,new_groups=blocks(u)>=4,
               new_rms=rms(expected)>=a.uniform_rms*.5,noise=rms(expected)>=2*sigma,
               slope=np.isfinite(b))
    ok=all(check.values())
    good=all(later.values())
    row=dict(source_id=a.source_id,rule=rule,n3=len(o),n4=len(h),used3=n_old,raw_pairs=before.sum(),
             missed_time=before.sum()-n,dt_max=p.dt.to_numpy()[before].max(initial=0) if before.any() else np.nan,
             pairs=n,shared_fraction=fraction,old_blocks=blocks(t),sampled_rms=rms(x),
             original=b3,reprocessed=b4,ratio=ratio,instability=abs(1-ratio),
             later_total=n_new,later_numeric=numeric,later_used=valid,later_fraction=retained,
             absent_time=h.g_obs_time.isna().sum(),gap=(~(m|h.old.to_numpy())&h.g_obs_time.notna()).sum(),
             later_blocks=blocks(u),later_rms=rms(expected),formal_error=gross,corrected_error=sigma,
             later=b,paired_ok=ok,later_ok=good,eligible=ok and good,
             stable=ok and .8<=ratio<=1.2,
             paired_losses="|".join(k for k,v in check.items() if not v) or "none",
             later_losses="|".join(k for k,v in later.items() if not v) or "none")
    if rule=="main":
        for k,label in [(-2,"minus2"),(-1,"minus1"),(1,"plus1"),(2,"plus2")]:
            row[label]=slope(model(a,u,k=k),g)
        row["quarter"]=slope(model(a,u,phase=.25),g)
        row["drift"]=np.max(abs(u-a.reference_time))*a.frequency_error if valid else np.nan
        row["later_residual"]=rms(g-b*expected)
        row["pair_residual"]=rms(z-b4*x)
        if terms is not None:
            for series,time,pred,m1,m2 in [("old",t,x,y,z),("new",u,expected,g,g)]:
                if len(time):
                    terms[series].append(pd.DataFrame(dict(source_id=a.source_id,t=time,
                        x=pred-a.geom_model_reference_level,y=m1-a.geom_model_reference_level,
                        z=m2-a.geom_model_reference_level)))
    return row


def table():
    x=read("models").merge(read("sizes"),on="source_id",validate="one_to_one")
    assert x.source_id.is_unique and len(x)==5547
    return x.sort_values("source_id")


def main():
    v=table()
    d=visits()
    by=[{k:z for k,z in x.groupby("source_id",sort=False)} for x in d]
    empty=[x.iloc[:0] for x in d]
    terms=dict(old=[],new=[])
    rows=[]
    for j,a in enumerate(v.itertuples()):
        args=[q.get(a.source_id,e) for q,e in zip(by,empty)]
        assert len(args[0])
        for mode in ("main","numeric","strict"):
            rows.append(score(a,*args,mode,terms))
        if j%500==0:
            print(j,len(rows),flush=True)
    t=pd.DataFrame(rows)
    assert len(t)==3*len(v) and not t.duplicated(["source_id","rule"]).any()
    save(t,"variants")
    a=read("positions").merge(t[t.rule.eq("main")],on="source_id",validate="one_to_one")
    a=a.merge(read("links")[["source_id","dr4","status","unreliable_g_photometry"]],
              on="source_id",validate="one_to_one").merge(read("sizes"),on="source_id",validate="one_to_one")
    assert len(a)==5547
    assert set(a.loc[a.n4>0,"source_id"])==set(a.loc[a.status=="retrieve","source_id"])
    assert a.n3.sum()==len(d[0]) and a.n4.sum()==len(d[1])
    save(a,"scores")
    for k,b in terms.items():
        q=pd.concat(b,ignore_index=True)
        assert len(q)==(a.pairs.sum() if k=="old" else a.later_used.sum())
        q.to_parquet(CACHE/(k+"_terms.parquet"),index=False)
    print(a.groupby(["area","legacy","pulsator"])[["source_id","paired_ok","later_ok","eligible"]].agg(
        {"source_id":"size","paired_ok":"sum","later_ok":"sum","eligible":"sum"}).to_string())
    print("Largest timing difference in seconds",a.dt_max.max(),"time failures",a.missed_time.sum())


if __name__=="__main__":
    main()
