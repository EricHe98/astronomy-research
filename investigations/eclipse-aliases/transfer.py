"""Third-camera transfer comparison locked in 5bb7002, plus parent-data diagnostics."""
from astropy.coordinates import EarthLocation,SkyCoord
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
from nsc_epochs import matches,retrieve
from cutouts import read
from census import np,pd,save
from phase import predict,ANCHOR
from seasons import original_gaia,valid,archive_series,N
from series import lookup

CTIO=EarthLocation.from_geodetic(-70.8065*u.deg,-30.169*u.deg,2200*u.m)
iers.conf.auto_download=False
SEED=611065
COLS=["flat","A","B"]


def merge_epochs():
    m=matches()
    data=retrieve()
    assert data.instrument.eq("c4d").all()
    targets=m[["ogle","id","identity"]].assign(target=True)
    others=m[["ogle","other","identity"]].dropna().rename(columns={"other":"id"}).assign(target=False)
    ids=pd.concat([targets,others],ignore_index=True)
    q=data.merge(ids,left_on="objectid",right_on="id",validate="many_to_one")
    assert len(q)==len(data)
    sky=read("nsc_fields")[["id","ra","dec"]].rename(columns={"ra":"ra_field","dec":"dec_field"})
    x=q.merge(sky,on="id",validate="many_to_one")
    r=read("season_roster")[["ogle","ra","dec"]].rename(columns={"ra":"ra4","dec":"dec4"})
    x=x.merge(r,on="ogle",validate="many_to_one")
    ra=np.where(x.target,x.ra4,x.ra_field)
    dec=np.where(x.target,x.dec4,x.dec_field)
    x["offset"]=np.hypot((x.ra-ra)*np.cos(np.radians(dec)),x.dec-dec)*3600
    x["night"]=np.floor(x.mjd).astype(int)
    time=Time(x.mjd.to_numpy()+x.exptime.to_numpy()/172800.,format="mjd",scale="utc",location=CTIO)
    x["t"]=(time.tdb+time.light_travel_time(SkyCoord(ra*u.deg,dec*u.deg))).jd
    x["year"]=np.floor((x.t-ANCHOR)/365.25).astype(int)
    return x


def prepare(d,kind):
    strict=kind=="strict"
    x=d.copy()
    checks=dict(magnitude=x.mag_auto.between(5,30,inclusive="neither"),
                uncertainty=x.magerr_auto.between(0,.1,inclusive="neither"),
                location=x.offset.lt(.6),seeing=x.seeing.between(0,1.5 if strict else 2.,inclusive="neither"),
                flags=x["flags"].between(0,0 if strict else 3))
    census=dict(total=len(x),nights_all=x.night.nunique())
    ok=np.ones(len(x),bool)
    for name,passed in checks.items():
        census[name]=int((ok&~passed).sum())
        ok &= passed.to_numpy()
    x=x.loc[ok].copy()
    good=x.groupby("filter").t.transform("size").ge(4)
    census["sparse"]=int((~good).sum())
    x=x[good].reset_index(drop=True)
    census.update(n=len(x),nights=x.night.nunique(),years=x.year.nunique(),detectors=x.ccdnum.nunique(),
                  bands=" ".join(sorted(x["filter"].unique())))
    assert census["total"]==sum(census[k] for k in checks)+census["sparse"]+len(x)
    return x,census


def forecast(a,train,x,shift=0):
    t,y,e=train
    d=x[["t","mag_auto","filter","night","year"]].copy()
    d["flat"]=0.
    for label,p in [("A",a.first),("B",a.second)]:
        source=((t-ANCHOR)/p)%1
        test=((x.t.to_numpy()-ANCHOR+shift/86400.)/p)%1
        d[label]=predict(source,y,test)
    return d


def score(d):
    aligned=d.copy()
    errors=d[COLS].rsub(d.mag_auto,axis="index")
    offsets=errors.groupby(d["filter"]).transform("median")
    aligned[COLS]=d[COLS]+offsets
    aligned["apart"]=abs(aligned.A-aligned.B)
    loss=abs(errors-offsets)
    loss["apart"]=aligned.apart
    per=loss.groupby([d.year,d.night],sort=True).mean().reset_index()
    mean=per[COLS+["apart"]].mean().to_dict()
    mean["advantage"]=mean["B"]-mean["A"]
    mean["direction"]="A" if mean["advantage"]>0 else "B" if mean["advantage"]<0 else "tie"
    return mean,per,aligned


def test(a,train,x,key,detailed):
    if x.empty:
        return dict(key,win="none",preference=False),[],[],[]
    d=forecast(a,train,x)
    r,per,aligned=score(d)
    out=dict(key,**r)
    for k in ["measid","exposure","ccdnum","flags","seeing","magerr_auto","offset"]:
        aligned[k]=x[k]
    for k in ["ogle","mode"]:
        aligned[k]=key[k]
    winner="A" if r["advantage"]>=0 else "B"
    other="B" if winner=="A" else "A"
    changes=[]
    limits=[]
    for label in [other,"flat"]:
        out["gain_"+label]=r[label]-r[winner]
    enough=key["n"]>=12 and key["nights"]>=6 and key["years"]>=3
    checks=dict(coverage=enough,gain=min(r[other],r["flat"])-r[winner]>.01)
    if detailed and enough:
        for j in [-180,180]:
            s,_,_=score(forecast(a,train,x,j))
            changes.append(dict(ogle=a.ogle,mode=key["mode"],test="seconds",value=j,**s))
        for j in sorted(d.year.unique()):
            s,_,_=score(d[d.year.ne(j)])
            changes.append(dict(ogle=a.ogle,mode=key["mode"],test="year_out",value=j,**s))
        checks["robust"]=all(s[winner]<min(s[other],s["flat"]) for s in changes)
        rng=np.random.default_rng(SEED+int(a.source_id[-6:]))
        for level in ["night","year"]:
            units,ix=np.unique(per[level],return_inverse=True)
            m=len(units)
            w=rng.multinomial(m,np.ones(m)/m,N)[:,ix]
            for rival in [other,"flat"]:
                draws=(w @ (per[rival]-per[winner]).to_numpy())/w.sum(axis=1)
                lo,mid,hi=np.percentile(draws,[2.5,50,97.5])
                limits.append(dict(ogle=a.ogle,mode=key["mode"],unit=level,n=m,trial=winner,
                                   rival=rival,lo=lo,mid=mid,hi=hi))
                checks[level+"_"+rival]=lo>0
    ok=detailed and all(checks.values())
    out.update(checks,win=winner if ok else "none",preference=ok)
    return out,changes,limits,aligned.to_dict("records")

def crosscheck(a,d):
    series={k:valid(z) for k,z in archive_series(a,d) if k in ("I","G")}
    for source,band in [("I","G"),("G","I")]:
        t,y,e=series[band]
        z=pd.DataFrame(dict(t=t,mag_auto=y,filter=band,night=np.floor(t-.5).astype(int),
                            year=np.floor((t-ANCHOR)/365.25).astype(int)))
        if len(series[source][0])<6 or len(z)==0:
            yield dict(ogle=a.ogle,role=a.role,train=source,test=band,n=len(z),available=False)
            continue
        pred=forecast(a,series[source],z)
        r,per,_=score(pred)
        # Report both night-equal and year-equal direction.
        v=per.groupby("year")[COLS].mean()
        yield dict(ogle=a.ogle,role=a.role,train=source,test=band,n=len(z),available=True,
                   years=len(v),year_mean=(v.B-v.A).mean(),years_A=(v.A<v.B).sum(),**r)


def main():
    epochs=merge_epochs()
    results=[]
    delete=[]
    intervals=[]
    aligned=[]
    cross=[]
    d=original_gaia()
    for a in read("season_roster").itertuples():
        cross.extend(crosscheck(a,d))
        train=valid(np.loadtxt(lookup("iv","I",a.ogle),ndmin=2))
        for mode in ["primary","strict","neighbour"]:
            q=epochs[epochs.ogle.eq(a.ogle)&epochs.target.eq(mode!="neighbour")]
            x,counts=prepare(q,mode)
            identity=bool(len(q) and q.identity.all())
            key=dict(ogle=a.ogle,role=a.role,mode=mode,identity=identity,**counts)
            s,c,l,b=test(a,train,x,key,mode=="primary")
            results.append(s)
            delete.extend(c)
            intervals.extend(l)
            aligned.extend(b)
    z=pd.DataFrame(results)
    keep=z[z["mode"].eq("primary")].copy()
    strict=z[z["mode"].eq("strict")].set_index("ogle").reindex(keep.ogle)
    enough=(strict.n.ge(12)&strict.nights.ge(6)&strict.years.ge(3)).to_numpy()
    keep["strict_estimable"]=enough
    keep["strict_reverse"]=enough&(keep.direction.fillna("none").to_numpy()!=strict.direction.fillna("none").to_numpy())
    keep["trusted"]=np.where(keep.identity&~keep.strict_reverse,keep.win,"none")
    control=keep[keep.role.eq("control")]
    count=control.trusted.eq("A").sum()
    wrong=control.trusted.eq("B").sum()
    keep["control_wins"]=count
    keep["control_false"]=wrong
    keep["controls"]=(count>=5 and wrong==0)
    keep["support"]=np.where(keep.controls,keep.trusted,"none")
    save(z,"nsc_scores")
    save(keep,"nsc_decision")
    save(pd.DataFrame(delete),"nsc_deletions")
    save(pd.DataFrame(intervals),"nsc_limits")
    save(pd.DataFrame(aligned),"nsc_predictions")
    save(pd.DataFrame(cross),"transfer")
    print("Controls",count,wrong,"out of",len(control))
    cols=["ogle","identity","total","n","nights","years","flat","A","B","apart","win","strict_reverse","support"]
    print(keep.loc[keep.role.ne("control"),cols].round(4).to_string(index=False))


if __name__=="__main__":
    main()
