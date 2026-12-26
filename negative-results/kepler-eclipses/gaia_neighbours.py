"""Can predicted light from neighbours account for the paired change?"""
import numpy as np
import pandas as pd
from basics import read,save
from gaia_fit import score,sources
from gaia_test import prepare
from gaia_download import data
from gaia_crowding import crowding


def test():
    xp=crowding()
    keys=["source_id","transit_id"]
    cols=[k for k in xp.columns if k.endswith("_flux")]
    x=prepare(data()).merge(xp[keys+cols],on=keys,how="outer",indicator=True,validate="one_to_one")
    r=read("gaia_colours").set_index("KIC")
    rows=[]
    events=[]
    for a in sources().itertuples():
        w=x[x.source_id==str(a.source_id)]
        v=w[w.use.eq(True)].sort_values("t").copy()
        matched=v._merge.eq("both")
        missing=v.crowding.eq(True)&~matched
        missing|=matched&v.crowding.eq(True)&v[cols].isna().all(axis=1)
        for band in ("bp","rp"):
            z=v[[c for c in cols if c.startswith(band+"_")]]
            v[band+"_ratio"]=z.abs().sum(axis=1)/v[band+"_flux"].median()
        risk=v[["bp_ratio","rp_ratio"]].max(axis=1)
        keep=~missing&(risk<=.01)
        rel=v[["bp_flux","rp_flux","g_flux"]]/v[["bp_flux","rp_flux","g_flux"]].median()
        for i in v.index[rel[["bp_flux","rp_flux"]].max(axis=1)>1.5]:
            events.append(dict(KIC=a.KIC,transit=str(v.at[i,"transit_id"]),bp=rel.at[i,"bp_flux"],
                rp=rel.at[i,"rp_flux"],g=rel.at[i,"g_flux"],info=v.at[i,"crowding"],
                matched=matched.at[i],estimated=risk.at[i] if matched.at[i] else np.nan,retained=keep.at[i]))
        s,j=score(v[keep],a)
        b=r.loc[a.KIC]
        rows.append(dict(KIC=a.KIC,group=a.group,primary=b.gate,base=b.contrast,
            only_xp=int(w._merge.eq("right_only").sum()),xp_on_good=int(matched.sum()),
            flagged=int(v.crowding.sum()),unresolved=int(missing.sum()),above=int((risk>.01).sum()),
            lower_quartile=risk.quantile(.25),median=risk.median(),q90=risk.quantile(.90),
            maximum=risk.max(),n=len(v),retained=keep.sum(),gate=s["gate"],
            contrast=s.get("contrast",np.nan),jackknife=s.get("jk",np.nan)))
    z=pd.DataFrame(rows)
    save(z,"gaia_neighbours")
    h=pd.DataFrame(events)
    save(h,"gaia_peak_audit")
    print(h[["info","matched","retained"]].sum())
    print(h[h.KIC.isin([7878402,10861842,11341950])].to_string(index=False))
    t=z[(z.primary=="pass")&(z.gate=="pass")]
    print(z[["n","retained","xp_on_good","only_xp","flagged","above","unresolved"]].sum())
    print(pd.crosstab(z.group,z.gate))
    print(t.groupby("group")[["base","contrast"]].agg(["size","median"]).round(5))
    print(t[t.group=="unequal"][["KIC","n","retained","base","contrast","jackknife"]].round(4).to_string(index=False))


if __name__=="__main__":
    test()
