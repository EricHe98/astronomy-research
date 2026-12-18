"""Post-test application of the 3x3 veto before fitting repeated positions to Gaia."""
import numpy as np
import pandas as pd

from census import write
from detect import read,clusters,accepted
from images import path_for


def run():
    data=read("masks")
    allrows=[]
    for held,prefix in [(False,""),(True,"held_")]:
        peaks=read(prefix+"peaks")
        original=read(prefix+"sources").query("rule=='main' and n>=2")
        pp=peaks[accepted(peaks,"main")].copy()
        alternative=pd.DataFrame(clusters(pp[pp.core3_bad==0],"main")).query("n>=2")
        for row in data[data.held==held].itertuples():
            result=dict(held=held,kepid=row.kepid,gaia=str(row.gaia),original=row.matched,
                        original_err=row.error,ambiguous=row.ambiguous,mask=row.mask)
            if row.matched:
                src=original[(original.kepid==row.kepid)&(original.group==row.group)].iloc[0]
                sat,unusable,nonfinite=0,0,0
                for name in src.files.split("+"):
                    u=pp[(pp.kepid==row.kepid)&(pp.file==name)]
                    u=u[np.hypot(u.east-row.east,u.north-row.north)<=.120001].nlargest(1,"contrast").iloc[0]
                    i,l=int(u.py),int(u.px)
                    area=np.s_[max(0,i-1):i+2,max(0,l-1):l+2]
                    with np.load(path_for(dict(kepid=row.kepid,file=name))) as z:
                        dq=z["dq"][area]
                        sat+=int(((dq&2)>0).sum())
                        unusable+=int(((dq&1)>0).sum())
                        nonfinite+=int((~np.isfinite(z["data"][area])).sum())
                assert bool(sat+unusable+nonfinite)==row.mask
                result.update(saturated=sat,unusable=unusable,nonfinite=nonfinite)
            v=alternative[alternative.kepid==row.kepid]
            r=np.hypot(v.east-row.pred_e,v.north-row.pred_n)
            result.update(recut_err=r.min(),recut_hit=bool((r<=.5).any()),recut_ambiguous=int((r<=.5).sum())>1)
            allrows.append(result)
    t=pd.DataFrame(allrows)
    write(t,"veto")
    h=t[t.held]
    print("Held-out recut",h.recut_hit.sum(),h.recut_ambiguous.sum(),h.loc[h.recut_hit,"recut_err"].max())
    print("DQ saturation",sum((h.saturated>0)&h.original),sum(h.unusable>0),sum(h.nonfinite>0))
    print("Any change",pd.crosstab(h.original,h.recut_hit))
    m=data[data.matched&data.held]
    for keep in [m.ambiguous.eq(False),m.span<.03]:
        print(m[keep].groupby("mask").error.agg(["size","median","max"]))


if __name__=="__main__":
    run()
