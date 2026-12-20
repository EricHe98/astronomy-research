"""Exploratory tests of changes within a visit and circular eclipse scales."""
from cutouts import read
from seasons import original_gaia,archive_series,valid
from phase import ANCHOR
from census import pd,np,save,CACHE
from transfer import forecast
from scale import size

STAR="OGLE-SMC-ECL-07689"


def differences(a,series):
    rows=[]
    for source,band in [("I","G"),("G","I")]:
        t,y,e=series[band]
        if len(series[source][0])<6:
            continue
        pred=forecast(a,series[source],pd.DataFrame(dict(t=t,mag_auto=y,filter=band,
                      night=np.floor(t-.5).astype(int),year=np.floor((t-ANCHOR)/365.25).astype(int))))
        # Keep all pairs beginning at least 57.6 minutes and at most 6 hours apart.
        # Choose disjoint pairs greedily by elapsed time, never by magnitude.
        candidates=[]
        for i in range(len(t)):
            for j in range(np.searchsorted(t,t[i]+.04),np.searchsorted(t,t[i]+.25,side="right")):
                candidates.append((t[j]-t[i],i,j))
        used=set()
        for dt,i,j in sorted(candidates,reverse=True):
            use=i not in used and j not in used
            if use:
                used.update([i,j])
            dm=y[j]-y[i]
            A=pred.A.iloc[j]-pred.A.iloc[i]
            B=pred.B.iloc[j]-pred.B.iloc[i]
            rows.append(dict(ogle=a.ogle,role=a.role,band=band,t1=t[i],t2=t[j],hours=dt*24,
                             year=pred.year.iloc[i],use=use,first=y[i],last=y[j],change=dm,
                             pair_error=np.hypot(e[i],e[j]),A=A,B=B,err_A=abs(A-dm),
                             err_B=abs(B-dm),err_flat=abs(dm)))
    return rows


def profile(t,y,p,m,shift):
    phi=((t-2457000)*2/p+shift/m)%1.
    index=np.floor(phi*m).astype(int)
    med=np.array([np.median(y[index==i]) if (index==i).any() else np.nan for i in range(m)])
    return med,index


def measure(med):
    m=len(med)
    if not np.isfinite(med).all():
        return dict(complete=False)
    i=med.argmax()
    base=np.percentile(med,25)
    bottom=med[i]
    mid=(base+bottom)/2
    if bottom<=base:
        return dict(complete=False)
    gap=[]
    for sign in [-1,1]:
        for j in range(1,m):
            v=med[(i+j*sign)%m]
            if v<mid:
                last=med[(i+(j-1)*sign)%m]
                gap.append(j-1+(last-mid)/(last-v))
                break
    assert len(gap)==2
    return dict(complete=True,depth=bottom-base,phase_fraction=sum(gap)/(2*m))


def folded(a,t,y,band,trial,p):
    # Draw complete observing seasons. A bin's precision is never better than
    # the year-to-year shift implied by the resampled season medians.
    year=np.floor((t-ANCHOR)/365.25).astype(int)
    m=32 if band=="I" else 12
    med,ix=profile(t,y,p,m,0.)
    rows=[]
    rng=np.random.default_rng(8365)
    for j in range(m):
        sel=ix==j
        h=np.array([np.median(y[sel&(year==k)]) for k in np.unique(year[sel])])
        point=lo=hi=np.nan
        if len(h):
            point=np.median(h)
        if len(h)>=3:
            b=np.median(rng.choice(h,(5000,len(h))),axis=1)
            lo,hi=np.percentile(b,[2.5,97.5])
        rows.append(dict(ogle=a.ogle,trial=trial,band=band,bin=j,n=sel.sum(),years=len(h),
                         phase=(j+.5)/m,median=point,lo=lo,hi=hi,raw=med[j]))
    return rows


def width(a,t,y,trial,p):
    years=np.floor((t-ANCHOR)/365.25).astype(int)
    for m in [20,30,40]:
        for shift in [0,.5]:
            for season in [None,*np.unique(years)]:
                pick=years!=season if season is not None else np.ones(len(years),bool)
                v,ix=profile(t[pick],y[pick],p,m,shift)
                result=measure(v)
                w=result.get("phase_fraction",np.nan)
                yield dict(ogle=a.ogle,trial=trial,bins=m,shift=shift,exclude=season,
                           min_count=np.bincount(ix,minlength=m).min(),**result,days=w*p,
                           projected_ratio=np.sin(np.pi*w),circular_2solar=size(p,2)*np.sin(np.pi*w))


def main():
    d=original_gaia()
    details=[]
    bins=[]
    widths=[]
    for a in read("season_roster").itertuples():
        series={k:valid(z) for k,z in archive_series(a,d) if k in ("I","G")}
        details.extend(differences(a,series))
        if a.ogle==STAR:
            for label,p in [("A",a.first),("B",a.second)]:
                for band in ["G","I"]:
                    t,y,e=series[band]
                    bins.extend(folded(a,t,y,band,label,p))
                    if band=="I":
                        widths.extend(width(a,t,y,label,p))
    r=pd.DataFrame(details)
    v=pd.DataFrame(widths)
    r.to_parquet(CACHE/"hour_pairs.parquet",index=False)
    save(r[r.ogle.eq(STAR)],"hour_pairs")
    counts=r.groupby(["ogle","band"]).agg(pairs=("hours","size"),disjoint=("use","sum")).reset_index()
    census=read("season_roster")[["ogle"]].merge(pd.DataFrame({"band":["G","I"]}),how="cross")
    save(census.merge(counts,how="left",validate="one_to_one").fillna(0),"pair_counts")
    save(v,"durations")
    save(pd.DataFrame(bins),"fold")
    q=r[r.use]
    z=q.groupby(["ogle","band","year"])[["err_A","err_B","err_flat"]].mean().reset_index()
    save(z,"hour_years")
    print(z[z.ogle.eq(STAR)].round(4).to_string(index=False))
    print(v.groupby("trial")[["days","circular_2solar","phase_fraction","depth"]].agg(["min","median","max"]).round(4).to_string())
    print(q[q.ogle.eq(STAR)].groupby("band").agg({"change":"size","hours":"median","err_flat":"max"}))


if __name__=="__main__":
    main()
