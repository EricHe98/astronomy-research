"""Validate paired transits and apply the predeclared simultaneous-colour tests."""
import re
import numpy as np
import pandas as pd
from astropy.time import Time
from basics import read,save,centered,C
from gaia_download import data
from gaia_fit import score,sources


def bits(value):
    return [int(x) for x in re.findall(r"-?\d+",str(value))]


def prepare(x):
    d=x.copy()
    good=np.ones(len(d),bool)
    for band in ("bp","rp","g"):
        good&=np.isfinite(d[band+"_flux"])&(d[band+"_flux"]>0)&np.isfinite(d[band+"_flux_error"])&(d[band+"_flux_error"]>0)
    dt=(d.rp_obs_time-d.bp_obs_time)*86400
    d["dt"]=dt
    good&=np.isfinite(dt)&(abs(dt)<120)&np.isfinite(d.g_obs_time)
    flags=d.xp_ccd_info_flags.map(bits)
    proc=d.phot_ccd_proc_flags.map(bits)
    d["sat"]=flags.apply(lambda v:any(b&1 for b in v))
    d["hot"]=flags.apply(lambda v:any(b&2 for b in v))
    d["processing"]=proc.apply(lambda v:any(b&(1+2+4+8+16+32+64+256+8192+16384) for b in v[-2:]))
    d["crowding"]=proc.apply(lambda v:any(b&4096 for b in v[-2:]))
    d["meta"]=flags.str.len().eq(2)&proc.str.len().eq(12)
    acq=d.transit_acq_flags.fillna(15).astype(int)
    ok=(d.bp_flux_error<.1*d.bp_flux)&(d.rp_flux_error<.1*d.rp_flux)
    d["rejection"]=np.select([~good,~d.meta,(acq&15)!=0,d.sat,~ok],
                        ["invalid","metadata","window","saturation","precision"],default="use")
    d["loose"]=good
    d["use"]=d.rejection=="use"
    d["strict"]=d.use&~d.hot&~d.processing&~d.crowding
    d["t"]=np.nan
    mid=(d.bp_obs_time+d.rp_obs_time)/2
    d.loc[good,"t"]=Time(2455197.5+mid[good].values,format="jd",scale="tcb").tdb.jd
    for band in ("g","bp","rp"):
        d.loc[good,band+"_tdb"]=Time(2455197.5+d.loc[good,band+"_obs_time"].values,format="jd",scale="tcb").tdb.jd
    return d.sort_values("t").reset_index(drop=True)


def main():
    x=data()
    assert not x.duplicated(["source_id","transit_id"]).any()
    d=prepare(x)
    results=[]
    leave=[]
    metadata=[]
    for a in sources().itertuples():
        v=d[d.source_id==str(a.source_id)]
        assert len(v)
        c=dict(KIC=a.KIC,group=a.group,records=len(v),paired=v.loose.sum(),strict=v.strict.sum(),
               gap_sec=v.dt.median(),bp_med_rel=(v[v.use].bp_flux_error/v[v.use].bp_flux).median(),
               rp_med_rel=(v[v.use].rp_flux_error/v[v.use].rp_flux).median())
        for name in ["invalid","window","saturation","precision","metadata","use"]:
            c[name]=sum(v.rejection==name)
        metadata.append(c)
        t=v[v.use]
        s,j=score(t,a)
        leave.extend(j)
        s["clean"]=a.gaia_clean
        s["dr4"]=str(a.source_id)
        for label in ("loose","strict"):
            q,_=score(v[v[label]],a)
            s[label+"_gate"]=q["gate"]
            s[label]=q.get("contrast",np.nan)
        results.append(s)
    info=pd.DataFrame(metadata)
    save(info,"gaia_counts")
    r=pd.DataFrame(results)
    save(r,"gaia_colours")
    save(pd.DataFrame(leave),"gaia_omissions")
    print(info[["records","paired","window","saturation","precision","metadata","use","strict"]].sum())
    print(pd.crosstab(r.group,r.gate).to_string())
    v=r[r.gate=="pass"]
    print(v.groupby("group")[["bp","rp","contrast","jk","three","five","minus","plus"]].median().round(4).to_string())
    print(v.groupby(["group","included"]).size())


if __name__=="__main__":
    main()
