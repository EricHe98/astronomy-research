"""Post-test diagnosis. Keep the primary table, including all pathological fits."""
import numpy as np
import pandas as pd
from basics import read,save,centered
from gaia_fit import score,sources
from gaia_test import prepare,bits
from gaia_download import data


def inspect():
    d=prepare(data())
    r=read("gaia_colours").set_index("KIC")
    rows=[]
    for a in sources().itertuples():
        v=d[(d.source_id==str(a.source_id))&d.use].copy()
        b=r.loc[a.KIC]
        q=v.phot_ccd_proc_flags.map(bits)
        bad=q.apply(lambda t:any(x&192 for x in t[-2:]))
        vals=v[["bp_flux","rp_flux","g_flux"]]
        norm=vals/vals.median()
        peak=norm[["bp_flux","rp_flux"]].max(axis=1)
        high=peak>1.5
        # DPAC flags the source accumulation, not the FoV time-series fit.
        s,_=score(v[~bad],a)
        x=dict(KIC=a.KIC,group=a.group,primary=b.gate,base=b.contrast,n=len(v),
            max_blue=norm.bp_flux.max(),max_red=norm.rp_flux.max(),
            at_peak_g=norm.g_flux.loc[peak.idxmax()],peaks=high.sum(),with_crowd=(high&v.crowding).sum(),
            with_accumulation=(high&bad).sum(),removed=bad.sum(),gate=s["gate"],
            contrast=s.get("contrast",np.nan),jk=s.get("jk",np.nan))
        if np.isfinite(b.anchor):
            phase=(v.t-b.anchor)*b.frequency
            for tag,center in (("first",0),("second",.5),("up",.25),("down",.75)):
                mask=abs(centered(phase-center))<=.07
                x[tag]=int(mask.sum())
                x[tag+"_loss"]=int((mask&bad).sum())
        rows.append(x)
    t=pd.DataFrame(rows)
    save(t,"gaia_spikes")
    print(t[["peaks","with_crowd","with_accumulation","removed"]].sum())
    print(t.groupby("group").agg(count=("KIC","size"),stars=("peaks",lambda s:sum(s>0))))
    print(t.filter(regex="^(first|second|up|down)").sum())
    print(pd.crosstab(t.group,t.gate))
    for group,g in t[t.gate=="pass"].groupby("group"):
        o=g[g.primary=="pass"]
        print(group,"all",len(g),g.contrast.median(),"common",len(o),o.base.median(),o.contrast.median())
    print(t[t.group=="unequal"][["KIC","peaks","removed","base","gate","contrast","jk"]].round(4).to_string(index=False))


if __name__=="__main__":
    inspect()
