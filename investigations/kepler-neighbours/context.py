"""Keep compact source-list and null-match diagnostics separate from the decision."""
from hashlib import sha256
import json
import numpy as np
import pandas as pd
from census import HERE,CACHE,WREN,write
from detect import read


def run():
    j=read("j_catalogue")
    small=j[j.kepid.isin(WREN)].sort_values(["kepid","sep"]).groupby("kepid").head(3)
    write(small,"j_nearest")
    s=read("sources").query("rule=='main' and n>=2")
    t=read("furlan_check").query("primary_sample")
    z=read("gaia_check").query("method=='roman' and primary_sample")
    rows=[]
    for v in read("radius_null").itertuples():
        p=s[(s.kepid==v.control)&(abs(s.sep-v.radius)<=.18)]
        for a in p.itertuples():
            w=pd.concat([t[t.kepid==v.control],z[z.kepid==v.control]])
            d=np.hypot(w.pred_e-a.east,w.pred_n-a.north)
            rows.append(dict(kepid=v.kepid,control=v.control,group=a.group,east=a.east,north=a.north,
                         nearest_known=d.min(),near_prior=d.min()<=.18))
    write(pd.DataFrame(rows),"confusion")
    starts=read("population").query("koi_disposition=='CONFIRMED'")
    g=read("geometry")
    prior=read("app_prior").query("target==1").set_index("kepoi_name")
    rows=[]
    for r in starts.itertuples():
        d=g[(g.kepoi_name==r.kepoi_name)&(g.Sep==r.Sep)&(g.m_KOI.fillna("-")==("-" if pd.isna(r.m_KOI) else r.m_KOI))]
        assert len(d)>0
        x=d.iloc[0]
        has=(x.basis!="unverified")
        outcome="geometric tension" if has and d.screen.eq(True).all() else "ambiguous"
        if not has:
            outcome="no qualifying pair"
        elif not d.complete.eq(True).all():
            outcome="missing astrometry"
        elif x.bright or x.comparable:
            outcome="diagnostic"
        elif not d.primary_consistent.eq(True).all():
            outcome="primary also fails"
        if r.secure<2:
            outcome="outside repeat sample"
        rows.append(dict(kepid=r.kepid,kepoi_name=r.kepoi_name,planet=r.kepler_name,
                    source=r.source,letter=r.m_KOI,sep=r.Sep,secure=r.secure,
                    app=prior.loc[r.kepoi_name,"relative_probability"] if r.kepoi_name in prior.index else np.nan,
                    bases="+".join(d.basis.unique()),tests=len(d) if has else 0,
                    all_geometries=has and d.screen.eq(True).all(),status=outcome))
    w=pd.DataFrame(rows)
    write(w,"outcomes")
    print(w.groupby(["source","status"]).size())
    meta={k:sha256((CACHE/k).read_bytes()).hexdigest() for k in ["TCEInput.txt","app/reports.tar"]}
    (HERE/"archive_hashes.json").write_text(json.dumps(meta,indent=2)+"\n")


if __name__=="__main__":
    run()
