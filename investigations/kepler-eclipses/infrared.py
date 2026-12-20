"""Blind-clock WISE test. Keep the whole sample and the cuts for each band."""
import sys
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric
import numpy as np
import pandas as pd
from basics import read,C,HERE,bjd,save,sample,centered,basis,QUAD
from fitting import fit,details,jackknife,windows
from optical import arrays


def unpack(a,kind):
    if kind=="neo":
        t=Table.read(C/f"neo-{a.KIC}.tbl",format="ascii.ipac").to_pandas()
    else:
        t=pd.read_csv(C/f"old-{a.KIC}.csv",dtype={"moon_masked":str,"cc_flags":str,"frame_id":str})
        t.columns=[k.removesuffix("_ep") for k in t.columns]
    if t.empty:
        return t
    t=t.sort_values("mjd").reset_index(drop=True)
    date=Time(t.mjd.to_numpy(),format="mjd",scale="utc")
    t["t"]=bjd(t.mjd,a.RA_ICRS,a.DE_ICRS)
    d=get_body_barycentric("earth",date).xyz.value
    n=SkyCoord(a.RA_ICRS,a.DE_ICRS,unit="deg").cartesian.xyz.value
    east=np.cross([0,-np.sin(.409093),np.cos(.409093)],n)
    t["scan"]=np.sign(east@d).astype(int)
    dt=date.jyear-2016.
    t["east"]=(t.ra-a.RA_ICRS)*3600*np.cos(np.deg2rad(a.DE_ICRS))-.001*dt*np.nan_to_num(a.pmRA)
    t["north"]=(t.dec-a.DE_ICRS)*3600-.001*dt*np.nan_to_num(a.pmDE)
    t["dist"]=np.hypot(t.east,t.north)
    t["obs"]=(t.scan_id.astype(str)+"_"+t.frame_num.astype(str)) if kind=="neo" else t.frame_id
    t["nearest"]=t.groupby("obs").dist.rank(method="first")==1
    t["season"]=1+(t.mjd.diff()>30).cumsum()
    t["blk"]=t.season
    t["px"]=((t.t-a.anchor)/a.p)%1
    return t


def select(t,a,kind,band):
    z=t.copy()
    j=int(band[-1])-1
    mag=z[band+"mpro"]
    unc=z[band+"sigmpro"]
    chi=z[band+"rchi2"]
    reason=[~z.nearest,z.dist>1.5,~(np.isfinite(mag)&(unc>0)),
            z.cc_flags.astype("string").str[j].fillna("-")!="0",z.moon_masked.astype("string").str[j].fillna("-")!="0"]
    labels=["duplicate","position","photometry","artifact","moon"]
    if kind=="neo":
        reason.extend([z[band+"sat"]!=0,~z.ph_qual.str[j].isin(["A","B"]),
                    ~z[band+"frtr"].astype("string").str.startswith("00").fillna(False)])
        labels.extend(["sat","signal","pixels"])
    reason.append(z.qi_fact!=1)
    labels.append("frame")
    z["reason"]=np.select([v.to_numpy(dtype=bool) for v in reason],labels,default="keep")
    z["tight"]=(z.reason=="keep")&(z.dist<.65)&(chi<3)&(z.nb==1)
    ref=mag[z.reason=="keep"].median()
    z["mag"]=mag
    z["f"]=10**(-.4*(mag-ref))
    z["err"]=np.hypot(.921034*unc,.012)
    cols=["mjd","t","obs","season","blk","scan","east","north","dist","px","mag","f","err","tight","reason"]
    z=z[cols].copy()
    z.to_csv(C/f"{a.KIC}-{kind}-{band}.csv",index=False)
    return z


def with_rep(z):
    return z[z.groupby("season").mjd.transform("size")>=2]


def compact(z):
    if len(z)<40 or z.season.nunique()<3:
        return np.nan
    r=fit(*arrays(z)[:4])[0]
    if r["cond"]>7 or r["d1"]+r["d2"]<=.10:
        return np.nan
    return r["A"]


def thin(r,z):
    # Nearest actual ZTF observation at each W1 phase. No synthetic light curve.
    p=r.px.to_numpy()
    target=z.px.to_numpy()
    ix=np.argsort(p)
    arg=np.searchsorted(p[ix],target)
    hi=ix[arg%len(p)]
    lo=ix[arg-1]
    ind=np.where(abs(centered(p[lo]-target))<abs(centered(p[hi]-target)),lo,hi)
    y=r.f.to_numpy()[ind]
    e=r.err.to_numpy()[ind]
    pars=fit(target,y,e,z.season.to_numpy())[0]
    return dict(thinned=pars["A"],thin_max=max(abs(centered(p[ind]-target))),unique_r=len(set(ind)))


def measure(z,a,kind,band,star):
    good=with_rep(z[z.reason=="keep"])
    pars=dict(KIC=a.KIC,group=a.group,kind=kind,band=band,clock=a.gate,
              n=len(good),seasons=good.season.nunique(),singletons=sum(z.reason=="keep")-len(good),
              tight_n=len(with_rep(z[z.tight])),median_mag=good.mag.median())
    if not np.isfinite(a.anchor):
        pars["gate"]="no_clock"
        return pars
    if len(good)<40 or good.season.nunique()<2:
        pars["gate"]="short"
        return pars
    args=arrays(good)
    pars.update(details(*args))
    decisions=[]
    if len(good)<100 or pars["seasons"]<8:
        decisions.append("short")
    if any(pars[tag]<6 or pars[tag+"_s"]<3 for tag in ["one","two","up","down"]):
        decisions.append("coverage")
    if pars["cond"]>5:
        decisions.append("condition")
    if pars["d1"]+pars["d2"]<=.10:
        decisions.append("denominator")
    pars["gate"]=";".join(decisions) or "pass"
    if pars["cond"]>10 or pars["seasons"]<3:
        return pars
    if len(good)-good.season.value_counts().max()>=32:
        pars["jk"]=jackknife(*args)
    bound=max(.003,a.phase_scatter if np.isfinite(a.phase_scatter) else .018)
    pars["minus"]=fit(args[0]-bound,*args[1:4])[0]["A"]
    pars["plus"]=fit(args[0]+bound,*args[1:4])[0]["A"]
    for tag,h in [("early",good.mjd<58500),("late",good.mjd>=58500),("forward",good.scan>0),("reverse",good.scan<0)]:
        pars[tag]=compact(with_rep(good[h]))
    pars["tight"]=compact(with_rep(z[z.tight]))
    pars["relaxed"]=compact(with_rep(z[z.reason.isin(["keep","frame"])]))
    if star is not None and len(star)>=50:
        pars.update(thin(star,good))
        pars["overlap"]=compact(with_rep(good[good.t.between(star.t.min(),star.t.max())]))
    for v in ("east","north"):
        pars[v+"_range"]=good.groupby("scan")[v].median().max()-good.groupby("scan")[v].median().min()
    return pars


def main():
    k=read("clocks")
    s=sample().merge(k.drop(columns="group"),on="KIC")
    out,counts=[],[]
    for a in s.itertuples():
        star=None
        if np.isfinite(a.anchor):
            v=pd.read_csv(C/f"optical-{a.KIC}.csv")
            star=v[v.band=="r"]
        for kind in ["neo","old"]:
            t=unpack(a,kind)
            for band in ["w1","w2"]:
                key=dict(KIC=a.KIC,kind=kind,band=band)
                if t.empty:
                    out.append(dict(**key,group=a.group,n=0,seasons=0,gate="no_source",clock=a.gate))
                    counts.append(dict(**key,reason="no_source",n=0))
                    continue
                z=select(t,a,kind,band)
                for reason,n in z.reason.value_counts().items():
                    counts.append(dict(**key,reason=reason,n=n))
                out.append(measure(z,a,kind,band,star))
    result=pd.DataFrame(out)
    save(result,"infrared")
    save(pd.DataFrame(counts),"wise_counts")
    v=result[(result.kind=="neo")&(result.band=="w1")]
    print(pd.crosstab(v.group,v.gate).to_string())
    w=v[(v.gate=="pass")&(v.clock=="pass")].merge(read("visible").query("band=='r'")[["KIC","A"]],on="KIC",suffixes=("","_r"))
    w["change"]=w.A_r-w.A
    print(w.groupby("group").agg({"KIC":"size","A_r":"median","A":"median","change":"median","jk":"median","thinned":"median"}).round(4))


if __name__=="__main__":
    main()
