"""Exploratory split. The boundary came from November 17 and is not a physical threshold."""
import json

import numpy as np
import pandas as pd

from census import HERE
from november import B,SEED
from october import score,uncertainty


def split(p):
    out={}
    for tag,d in [("all",p),("outside",p[~p.in_reduction])]:
        bins={}
        sums=[]
        for label,t in [("lower",d[d.drift<=.03]),("higher",d[d.drift>.03])]:
            bins[label]=score(t)
            bins[label]["median_I_amplitude"]=float(t.amplitude.median())
            bins[label]["median_period"]=float(t.period.median())
            sums.append(t.assign(raw2=(t.delta-t.offset)**2,adj2=(t.delta-t.offset-t.prediction)**2)
                        .groupby("det18")[["raw2","adj2"]].sum())
        v=pd.concat(sums,axis=1).fillna(0)
        m=len(v)
        samples=np.random.default_rng(SEED).multinomial(m,np.full(m,1/m),size=B)@v.to_numpy()
        draws=samples[(samples[:,0]>0)&(samples[:,2]>0)]
        lo,hi=1-np.sqrt(draws[:,1::2]/draws[:,::2]).T
        bins["lower"]["interval"]=np.percentile(lo,[2.5,97.5]).tolist()
        bins["higher"]["interval"]=np.percentile(hi,[2.5,97.5]).tolist()
        bins["gain_contrast_interval"]=np.percentile(lo-hi,[2.5,97.5]).tolist()
        bins["missing_draws"]=B-len(draws)
        out[tag]=bins
    return out


if __name__=="__main__":
    t=pd.read_csv(HERE/"reserve_ledger.csv").merge(
        pd.read_csv(HERE/"optical_parent.csv")[["ogle","amplitude","period"]],on="ogle")
    keep=t[(t.group=="primary")&(t.arm=="locked")&(t.status=="usable")]
    out={}
    for date,d in keep.groupby("date"):
        v=split(d)
        for tag,q in v.items():
            print(date,tag,[(q[k]["n"],round(q[k]["gain"],3),np.round(q[k]["interval"],3).tolist())
                           for k in ["lower","higher"]],np.round(q["gain_contrast_interval"],3))
        out[date]=v
    (HERE/"clock_quality.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
