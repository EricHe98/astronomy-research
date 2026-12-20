"""Secondary season-by-season comparison with the fixed 52 control stars.

The two series used in the catalogues are not independent validations of those
catalogues. See SEASONS.md for the conditions set after the catalogue screen.
"""
import io
import numpy as np
import pandas as pd
from series import gaia,lookup
from cutouts import read
from census import CACHE,save
from phase import score_series,COLUMNS,ANCHOR
from periods import SID
N=5000
SEED=419064


def original_gaia():
    ids=sorted(read("season_roster").source_id)
    d=pd.concat([gaia(ids[i:i+13]) for i in range(0,len(ids),13)],ignore_index=True)
    valid=np.isfinite(d[["g_obs_time","g_flux","g_flux_error","g_mag"]]).all(axis=1)
    valid &= d.g_flux.gt(0)&d.g_flux_error.gt(0)&d.g_n_obs.gt(0)
    d["t"]=2455197.5+d.g_obs_time
    d["y"]=d.g_mag
    d["e"]=(2.5/np.log(10))*d.g_flux_error/d.g_flux.where(valid)
    return d


def archive_series(a,d):
    q=d[d.source_id.eq(a.source_id)]
    yield "G",q[["t","y","e"]].to_numpy()
    for k in ("I","V"):
        f=lookup("iv",k,a.ogle)
        if f.is_file():
            z=np.loadtxt(f,ndmin=2)
            assert z.shape[1]==3 and z[:,0].min()>2450000
            yield k,z
        else:
            yield k,np.empty((0,3))
    names=read("eros_coverage")
    for name in names.loc[names.ogle.eq(a.ogle)&names._r.le(1),"EROS"]:
        lines=(CACHE/("eros_"+name+".tsv")).read_text(encoding="latin1").splitlines()
        rows=[l for l in lines if l.startswith(name)]
        assert len(rows)>0
        q=pd.read_csv(io.StringIO("\n".join(rows)),sep="\t",header=None,dtype=str)
        assert q.shape[1]==6
        for k,j in [("ER",2),("EB",4)]:
            z=q.iloc[:,[1,j,j+1]].apply(pd.to_numeric,errors="coerce").to_numpy(dtype=float,copy=True)
            # EROS EHJD is approximately MJD - 49999.5 (EROS collaboration, Afonso et al.).
            z[:,0]+=2450000
            assert np.nanmin(z[:,0])>2450000 and np.nanmax(z[:,0])<2453000
            bad=(z[:,2]>=.30)|(z[:,1]<=0)|(z[:,1]>=30)
            z[bad,2]=np.nan
            yield k,z


def valid(z):
    mask=np.isfinite(z).all(axis=1)&(z[:,2]>0)
    t,y,e=z[mask].T
    i=np.argsort(t,kind="stable")
    return t[i],y[i],e[i]


def window(t,f):
    if not len(t):
        return np.nan
    return abs(np.exp(2j*np.pi*(t-t.min())*f).mean())


def choose_benefits(res):
    x=res[:,1:4].min(axis=1)
    y=res[:,4:7].min(axis=1)
    return dict(A_gain=y-x,A_constant=res[:,0]-x,B_gain=x-y,B_constant=res[:,0]-y,
                direct=res[:,4]-res[:,1])


def examine(a,band,z):
    key=dict(ogle=a.ogle,band=band,role=a.role,paired=a.paired)
    summary,years=score_series(*z.T,a.first,a.second)
    t,y,e=valid(z)
    actual=abs(2/a.first-2/a.second)
    reflect=2/a.first+2/a.second
    f=min([actual,reflect],key=lambda k:abs(k-SID))
    output=dict(**key,**summary,window_sid=window(t,SID),window_solar=window(t,1.),
                window_exact=window(t,f),frequency=f)
    if not years:
        return dict(output,stable="absent"),[],[],[]
    yy=pd.DataFrame(years)
    err=yy[COLUMNS].to_numpy()
    freq=1/a.first
    shifts=[]
    for sign in [-1,1]:
        p=1/(freq+sign*a.frequency_error)
        row,_=score_series(t,y,e,p,a.second)
        output["minus" if sign==-1 else "plus"]=-row["direct_gain"]
        shifts.append(-row["direct_gain"])
    rng=np.random.default_rng(SEED+int(a.source_id[-7:]))
    n=len(yy)
    w=rng.multinomial(n,np.full(n,1/n),N)
    draws=choose_benefits((w @ err)/n)
    intervals=[]
    for label,s in draws.items():
        lo,mid,hi=np.quantile(s,[.025,.5,.975])
        intervals.append(dict(**key,measure=label,n=n,lo=lo,mid=mid,hi=hi))
        output[label+"_lo"]=lo
    gates=[]
    stable=[]
    for side,label,sign in [("A","gaia",1),("B","ogle",-1)]:
        tests=dict(best=summary["winner"]==label,omit=summary["winner_always"],
                   gain=-sign*summary["gain"]>.003,
                   constant=summary[label+"_flat"]>.003,
                   lower=output[side+"_gain_lo"]>0,flat_lower=output[side+"_constant_lo"]>0,
                   direct=-sign*summary["direct_gain"]>0)
        gates.append(dict(**key,side=side,**tests,passed=all(tests.values())))
        if all(tests.values()):
            stable.append(side)
    assert len(stable)<=1
    output["stable"]=stable[0] if stable else "undecided"
    output["shift_stable"]=all(-summary["direct_gain"]*s>0 for s in shifts)
    season=np.floor((t-ANCHOR)/365.25).astype(int)
    for k in years:
        mask=season!=k["year"]
        rr,_=score_series(t[mask],y[mask],e[mask],a.first,a.second)
        k.update(key,refit=rr.get("winner","absent"),refit_gain=rr.get("gain"),
                 refit_direct=rr.get("direct_gain"),retained=mask.sum())
    return output,years,gates,intervals

def review(s):
    # A is DR4. B is OGLE (or a false period for controls).
    r=s[s.role.eq("control")&s.band.isin(["G","I"])]
    counts=[]
    for channel,sub in r.groupby("band"):
        assert len(sub)==52
        regions=list(sub.groupby(sub.ogle.str.slice(5,8)))
        for label,v in [("all",sub),*regions,*list(sub.groupby("paired"))]:
            wins=v.stable.eq("A").sum()
            false=v.stable.eq("B").sum()
            counts.append(dict(band=channel,paired=label,n=len(v),correct=wins,incorrect=false,
                               undecided=len(v)-wins-false,measurable=v.reason.eq("measured").sum(),
                               passes=wins>=26 and not false if label=="all" else None))
    checks=pd.DataFrame(counts)
    enough=bool(checks.loc[checks.paired.eq("all"),"passes"].all())
    summary=[]
    for name,h in s.groupby("ogle"):
        q=h.set_index("band")
        a=q.loc["G"]
        b=q.loc["I"]
        same=a.stable if a.stable in ["A","B"] and a.stable==b.stable else "none"
        secure=bool(a.get("shift_stable",False) and b.get("shift_stable",False)) if same!="none" else False
        window=b.window_exact>a.window_exact
        summary.append(dict(ogle=name,role=a.role,G=a.stable,I=b.stable,V=q.loc["V","stable"],
                            common=same,shifts=secure,higher_I=window,controls=enough,
                            supports_ground_alias=(same=="A" and secure and window and enough),
                            G_window=a.window_exact,I_window=b.window_exact,
                            G_gain=-a.get("gain",np.nan),I_gain=-b.get("gain",np.nan)))
    return checks,pd.DataFrame(summary)


def main():
    d=original_gaia()
    data=[]
    years=[]
    gates=[]
    limits=[]
    for a in read("season_roster").itertuples():
        for tag,z in archive_series(a,d):
            summary,yy,cond,lim=examine(a,tag,z)
            data.append(summary)
            years.extend(yy)
            gates.extend(cond)
            limits.extend(lim)
    s=pd.DataFrame(data)
    save(s,"season_scores")
    e=read("eros_coverage")
    e=e.loc[e._r.le(1),["ogle","_r","EROS","RmagMed","BmagMed"]].copy()
    e=e.merge(read("season_roster")[["ogle","max_i","max_v"]],on="ogle",validate="one_to_one")
    e["RI"]=e.RmagMed-e.max_i
    e["BV"]=e.BmagMed-e.max_v
    e["unsafe"]=e._r.gt(.6)|e.RI.abs().gt(.8)|e.BV.abs().gt(.8)
    e["missing_colour"]=e.BV.isna()|e.RI.isna()
    save(e,"eros_identity")
    save(pd.DataFrame(years),"season_errors")
    save(pd.DataFrame(gates),"season_gates")
    save(pd.DataFrame(limits),"season_limits")
    c,v=review(s)
    save(c,"season_controls")
    save(v,"season_decision")
    print(c[c.paired.eq("all")].to_string(index=False))
    print(v[v.role.ne("control")].round(4).to_string(index=False))
    print(s[s.band.isin(["ER","EB"])][["ogle","band","valid","stable","winner","gain"]].to_string(index=False))


if __name__=="__main__":
    main()
