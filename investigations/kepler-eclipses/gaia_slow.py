"""Repeat the uncertainty calculation with common half-year seasons for slow changes."""
import json
import numpy as np
import pandas as pd
from basics import read,save,HERE,C,basis,centered,QUAD
from gaia_test import prepare
from gaia_download import data
from gaia_fit import coeff,pair
from fitting import timing
from gaia_budget import weights,N,limits


def main():
    q=read("gaia_results").set_index("KIC")
    d=prepare(data())
    d=d[d.use]
    rows=[]
    for k,a in q.iterrows():
        v=d[d.source_id==str(q.at[k,"dr4"])]
        assert len(v)==a.n
        f=a.frequency
        ref=a.anchor-a.offset/f
        p=(v.g_tdb.to_numpy()-ref)*f
        t=(v[["bp_tdb","rp_tdb"]].to_numpy()-ref)*f
        flux=v[["bp_flux","rp_flux"]].to_numpy()
        g=v.g_flux.to_numpy()
        season=np.floor((v.t.to_numpy()-2457023.5)/182.625).astype(int)
        for h in np.unique(season):
            keep=season!=h
            b,_=coeff(p[keep],g[keep],4)
            off,_=timing(p[keep],b[1:])
            m=pair(t[keep]-off,flux[keep])
            rows.append(dict(KIC=k,season=h,date=4*h,dropped=int(sum(~keep)),contrast=m["contrast"],condition=m["cond"]))
    l=pd.DataFrame(rows)
    save(l.drop(columns="date"),"gaia_seasons")
    rng=np.random.default_rng(119149)
    b=weights(q,l,rng)
    # Do not let longer blocks reduce the original dispersion or the comparison floor.
    s=np.sqrt(np.maximum(0,q.sd.to_numpy()**2-b.std(axis=0)**2))
    y=q.contrast.to_numpy()+b+rng.standard_normal(b.shape)*s
    z=json.loads((HERE/"gaia_budget.json").read_text())
    out={}
    draws={}
    for label in ("unequal","similar","intermediate"):
        ids=np.flatnonzero(q.group==label)
        take=rng.choice(ids,(N,len(ids)))
        draws[label]=np.median(y[np.arange(N)[:,None],take],axis=1)
    draws["excess"]=draws["unequal"]-draws["similar"]
    for k,v in draws.items():
        r=limits(v)
        e=z[k]["method"]+z[k]["systematic"]
        out[k]=dict(scatter=r,low=r["low"]-e,high=r["high"]+e)
    (HERE/"gaia_slow.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(len(l),l.condition.max(),out["unequal"],out["excess"])


if __name__=="__main__":
    main()
