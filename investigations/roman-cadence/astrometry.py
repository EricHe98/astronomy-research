"""Post-selection positional baselines. No pulse fit enters the unshifted choices."""
from windows import read,save,np,pd,unit
from align import path

RULES=["first","near","wide","shift_near","shift_wide"]


def offset(a,g):
    pool=g.loc[g.late_det.ne(a.late_det)].copy()
    xyz=unit(pool.ra.values,pool.dec.values)
    near=pool.iloc[np.argsort(np.linalg.norm(xyz-unit(a.ra,a.dec),axis=1))[:10]]
    assert len(near)==10 and a.id not in set(near.id)
    east=3600*(near.late_ra-near.ra)*np.cos(np.deg2rad(near.dec))
    north=3600*(near.late_dec-near.dec)
    return east.median(),north.median(),"/".join(near.id.str[-5:])


def select(a,guide):
    dx,dy,refs=offset(a,guide)
    with np.load(path(a.id,"late")) as z:
        inner=np.isin(z["role"],["target","near"])
        use=np.isfinite(z["mag"][:,inner]+z["err"][:,inner])
        t=z["time"][:,None]
        span=(np.where(use,t,-np.inf).max(axis=0)-np.where(use,t,np.inf).min(axis=0))*24
        eligible=(use.sum(axis=0)>=400)&(span>=16)
        east=(z["ra"][inner]-a.ra)*3600*np.cos(np.deg2rad(a.dec))
        north=(z["dec"][inner]-a.dec)*3600
        row=z["row"][inner]
        out=dict(id=a.id,dx=dx,dy=dy,refs=refs,inner=len(row),first=a.late_nominal_row)
        for name in RULES[1:]:
            shifted=name.startswith("shift")
            dist=np.hypot(east-dx,north-dy) if shifted else z["sep"][inner]
            ok=eligible&(dist<=(.35 if name.endswith("near") else 2))
            out[name+"_n"]=ok.sum()
            out[name]=row[ok][np.argmin(dist[ok])] if ok.any() else np.nan
            out[name+"_sep"]=dist[ok].min() if ok.any() else np.nan
    return out


def counts(d,sample,omit="",det=0):
    for key in RULES:
        agree=d[key].eq(d.late_best_row)
        hit=d["first"].eq(d.late_best_row)
        missing=d[key].isna()
        yield dict(sample=sample,omit=omit,detector=det,rule=key,n=len(d),agree=agree.sum(),
                   fraction=agree.mean(),empty=missing.sum(),other=(~missing&~agree).sum(),
                   recovered=(~hit&agree).sum(),lost=(hit&~agree).sum())


def run():
    g=read("guide")
    p=read("positions").query("late==648").merge(read("targets")[["id","ra","dec"]],on="id",validate="one_to_one")
    results=pd.DataFrame([select(a,g) for a in p.itertuples()])
    cols=["id","late_det","early_det","repeat","late_best_row","lost_repeat","changed_detector","comparison"]
    out=p[cols].merge(results,on="id",validate="one_to_one")
    out=out.merge(g[["id","both"]],on="id",how="left",validate="one_to_one")
    out.loc[~out.repeat,"late_best_row"]=np.nan
    assert len(out)==201 and out.repeat.sum()==len(g)
    save(out,"astrometry")
    r=out[out.repeat]
    assert (r["first"].eq(r.late_best_row)==~r.lost_repeat).all()
    summary=[]
    for name,q in [("repeat",r),("stress",r[r.both.eq(True)])]:
        summary.extend(counts(q,name))
        summary.extend(counts(q[q.comparison.eq("reserved_detectors")],name+"_reserved"))
        summary.extend(counts(q[q.changed_detector],name+"_changed"))
        if name=="stress":
            for visit in ("late","early"):
                k=visit+"_det"
                for det in sorted(q[k].unique()):
                    summary.extend(counts(q[q[k]!=det],name,visit,det))
    df=pd.DataFrame(summary)
    save(df,"astrometry_counts")
    print(df[df.omit.eq("")].round(4).to_string(index=False))
    print(df[df.omit.ne("")].groupby("rule").fraction.agg(["min","max"]).round(4))
    print(out[["dx","dy"]].describe().round(4))


if __name__=="__main__":
    run()
