"""Fit the visible-light clock and score r, g, i. No WISE or Roman input flux."""
import sys
import numpy as np
import pandas as pd
from basics import read,C,HERE,bjd,sample,save,centered,mad
from fitting import clock,details,jackknife,fit,timing


def raw(a):
    f=C/f"lc-{a.KIC}.csv"
    d=pd.read_csv(f,dtype={"oid":str})
    d["reason"]=np.select([d.catflags!=0,~d.mag.between(8,24),~d.magerr.between(.001,.15)],
                           ["flags","magnitude","error"],default="keep")
    d=d.sort_values(["magerr","oid"])
    h=d.reason=="keep"
    d.loc[d[h].index[d[h].duplicated(["filtercode","expid"])],"reason"]="duplicate"
    v=d.copy()
    v["KIC"]=a.KIC
    counts=v.groupby(["KIC","filtercode","reason"]).size().reset_index(name="n")
    x=d[d.reason=="keep"].sort_values("mjd").copy()
    if x.empty:
        if d.empty:
            counts=pd.DataFrame([dict(KIC=a.KIC,filtercode="none",reason="no_source",n=0)])
        return x.assign(band=pd.Series(dtype=str)),counts
    x["t"]=bjd(x.mjd,a.RA_ICRS,a.DE_ICRS)
    x["season"]=pd.to_datetime(x.mjd-40587,unit="D").dt.year
    x["blk"]=x.season.astype(str)+"-"+x.oid
    x["band"]=x.filtercode.str[-1]
    x["f"]=10**(-.4*(x.mag-x.groupby("band").mag.transform("median")))
    # Convert magnitude uncertainty at a common reference to avoid upweighting downward noise.
    x["err"]=np.hypot(.921034*x.magerr,.008)
    return x,counts


def arrays(z):
    return [z.px.to_numpy(),z.f.to_numpy(),z.err.to_numpy(),z.blk.to_numpy(),z.season.to_numpy()]


def points(a):
    x,counts=raw(a)
    y=x[x.band=="r"]
    info=dict(KIC=a.KIC,group=a.group,nr=len(y))
    out=[]
    s=[]
    if len(y)<50 or y.season.nunique()<2 or np.ptp(y.t.to_numpy())<300:
        info["gate"]="no_clock"
        return info,out,s,counts
    t=y.t.to_numpy()
    old=a.epoch+2400000
    solution=clock(t,y.f.to_numpy(),y.err.to_numpy(),y.blk.to_numpy(),old,a.per)
    info.update(solution)
    p=solution["p"]
    anchor=solution["anchor"]
    info["back"]=centered((old-anchor)/p)
    x["px"]=((x.t-anchor)/p)%1
    x[["band","oid","mjd","t","px","season","blk","f","err"]].to_csv(C/f"optical-{a.KIC}.csv",index=False)
    for band in ("r","g","i"):
        z=x[x.band==band]
        row=dict(KIC=a.KIC,group=a.group,band=band,n=len(z))
        out.append(row)
        if len(z)<40 or z.season.nunique()<2:
            continue
        args=arrays(z)
        row.update(details(*args))
        if len(z)-z.season.value_counts().max()>=32:
            row["jk"]=jackknife(*args)
        for h,b in z.groupby("season"):
            entry=dict(KIC=a.KIC,band=band,season=h,n=len(b),date=b.t.mean())
            s.append(entry)
            if len(b)<38:
                continue
            u=arrays(b)
            w,coef,_,_=fit(*u[:4],n=4)
            entry.update(w)
            entry["shift"],entry["gap"]=timing(u[0],coef)
    a0=out[0]
    ok=[r for r in s if r["band"]=="r" and r.get("cond",np.inf)<6]
    shifts=np.array([r["shift"] for r in ok])
    info["timed"]=len(ok)
    if len(ok)>=3:
        info["phase_scatter"]=np.std(shifts,ddof=1)
        info["phase_max"]=max(abs(shifts))
        info["scatter"]=mad(np.array([r["A"] for r in ok]))
    # Keep a single accumulated reason list, including all later sensitivity calculations.
    reasons=[]
    if len(y)<120 or len(ok)<3:
        reasons.append("short")
    if abs(solution["drift"])>.77 or abs(solution["centering"])>.09 or abs(solution["gap"])>.05:
        reasons.append("clock")
    if info.get("phase_scatter",1)>.018 or info.get("phase_max",1)>.045:
        reasons.append("unstable")
    if a0["cond"]>4 or min(a0[k] for k in ("one","two","up","down"))<6:
        reasons.append("coverage")
    if min(a0["d1"],a0["d2"])<.04 or a0["d1"]+a0["d2"]<.21:
        reasons.append("shallow")
    info["gate"]=";".join(reasons) or "pass"
    return info,out,s,counts


def main(partial=False):
    info,results,seasons,counts=[],[],[],[]
    for a in sample().itertuples():
        if partial and not (C/f"lc-{a.KIC}.csv").is_file():
            continue
        i,o,s,c=points(a)
        info.append(i)
        results+=o
        seasons+=s
        counts.append(c)
    k=pd.DataFrame(info)
    v=pd.DataFrame(results)
    print(pd.crosstab(k.group,k.gate).to_string())
    if not v.empty:
        print(v[v.KIC.isin(k[k.gate=="pass"].KIC)].groupby(["group","band"])[["A","a4","a8","abin","jk","noise"]].median().round(4))
    if partial:
        k.to_csv(C/"clocks_partial.csv",index=False)
        v.to_csv(C/"fits_partial.csv",index=False)
        return
    save(k,"clocks")
    save(v,"visible")
    save(pd.DataFrame(seasons),"optical_seasons")
    save(pd.concat(counts),"optical_counts")


if __name__=="__main__":
    main("--partial" in sys.argv)
