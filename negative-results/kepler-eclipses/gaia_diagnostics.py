"""Ordering, brightness, calibration and sample checks for simultaneous Gaia colours."""
import numpy as np
import pandas as pd
from astropy.time import Time
from basics import read,save,basis,QUAD,measures,centered
from gaia_fit import sources,coeff,blocks
from gaia_download import data
from gaia_test import prepare


def diagnostics():
    d=prepare(data())
    r=read("gaia_colours").set_index("KIC")
    predictions=read("gaia_predictions").query("model=='CK40' and shift==0").set_index("KIC")
    rows=[]
    for a in sources().itertuples():
        t=d[d.source_id==str(a.source_id)]
        v=t[t.use]
        b=r.loc[a.KIC]
        x=dict(KIC=a.KIC,group=a.group,gate=b.gate,prior=b.included,
               g_bright=v.g_mag.min(),g_faint=v.g_mag.max(),one_class=v.g_mag.between(13,16).all(),
               start_jd=v.t.min(),end_jd=v.t.max(),blocks=len(np.unique(blocks(v))),
               xp_flagged=int(v.crowding.sum()),proc_flagged=int(v.processing.sum()),
               reported_bp=len(t[t.bp_flux.notna()]),reported_rp=len(t[t.rp_flux.notna()]),
               usable_blue=a.bp_usable,usable_red=a.rp_usable)
        rows.append(x)
        if not np.isfinite(b.anchor):
            continue
        p=(v.g_tdb.to_numpy()-b.anchor)*b.frequency
        c,_=coeff(p,v.g_flux.to_numpy(),4)
        m=measures(c[0]+basis(QUAD,4)@c[1:])
        x.update(g=m["A"],g1=m["d1"],g2=m["d2"],g_between=min(b.bp,b.rp)<=m["A"]<=max(b.bp,b.rp),
                 absolute=abs(b.bp)-abs(b.rp),swap=b.bp*b.rp<0,
                 midpoint_difference=b.midpoint-b.contrast)
        if np.isfinite(a.reference_time) and np.isfinite(a.derived_primary_ecl_phase):
            geom=Time(2455197.5+a.reference_time+a.derived_primary_ecl_phase/a.frequency,
                      format="jd",scale="tcb").tdb.jd
            x["gaia_phase"]=float(centered((geom-b.anchor)*b.frequency))
            x["opposite"]=abs(x["gaia_phase"])>.25
        if a.KIC in predictions.index:
            est=predictions.loc[a.KIC]
            x.update(bp_res=b.bp-est.BP,rp_res=b.rp-est.RP,g_res=m["A"]-est.G,
                     pair_res=b.contrast-est.contrast,ztf_g_res=est.g_gap)
    z=pd.DataFrame(rows)
    save(z,"gaia_diagnostics")
    v=z[z.gate=="pass"]
    print(v.groupby("group")[["g","g_between","absolute","swap","one_class","midpoint_difference"]].mean().round(5))
    print(v.groupby("group")[["bp_res","g_res","rp_res","pair_res","ztf_g_res"]].median().round(4))
    print(pd.crosstab(v.group,v.opposite))
    for g,t in v.groupby("group"):
        k=r.loc[t[t.one_class].KIC]
        print(g,len(k),k.contrast.median(),t.absolute.median(),t.midpoint_difference.abs().max())


if __name__=="__main__":
    diagnostics()
