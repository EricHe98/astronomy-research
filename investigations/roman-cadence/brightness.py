"""Paired flux contrasts at the two nominated positions. No period or position search."""
from align import path,ARC
from windows import pd,np,read,save


def row(z,r):
    return np.flatnonzero(z["row"]==r).item()


def inner(z):
    return np.isin(z["role"],["near","target"])


def contrast(a,b):
    return -2.5*np.log10(a.mean()/b.mean())


def estimate(z,i,j):
    ok=np.isfinite(z["mag"][:,i]+z["mag"][:,j])
    iv=np.flatnonzero(ok)
    d=dict(n=len(iv),hours=24*np.ptp(z["time"][iv]) if len(iv) else 0.)
    if not len(iv):
        return d
    # Subtracting the per-exposure magnitude offset multiplies flux by 10^(0.4 Z).
    cal=10**(.4*z["zp"][iv])
    a=z["flux"][iv,i]*cal
    b=z["flux"][iv,j]*cal
    m=contrast(a,b)
    groups=iv//108
    cuts=np.unique(groups)
    jk=np.nan
    if len(cuts)>1:
        sub=np.array([contrast(a[groups!=k],b[groups!=k]) for k in cuts])
        jk=np.sqrt((len(cuts)-1)*np.var(sub))
    return dict(**d,groups=len(cuts),near_AB=31.4-2.5*np.log10(a.mean()),
                pulse_AB=31.4-2.5*np.log10(b.mean()),delta=m,block=jk,
                alternative=np.median(-2.5*np.log10(a/b)),factor=10**(m/5))


def compare(a,stars):
    common=dict(id=a.id,both=a.both,lost_repeat=a.lost_repeat,late_det=a.late_det,early_det=a.early_det,
                late_wide=a.wide,late_pulse=a.late_best_row,early_pulse=a.early_best_row)
    if a.wide==a.late_best_row:
        return dict(**common,status="same")
    with np.load(path(a.id,"late")) as z:
        i,j=row(z,a.wide),row(z,a.late_best_row)
        long=estimate(z,i,j)
        common.update({"late_"+k:v for k,v in long.items()})
        sky=z["sky"]
        which=inner(z)
        common["separation"]=ARC*np.linalg.norm(sky[i]-sky[j])
        common["late_alt_score"]=stars["late"].loc[(a.id,a.wide),"primary_score"]
    with np.load(path(a.id,"early")) as z:
        ds=ARC*np.linalg.norm(z["sky"]-sky[i],axis=1)
        match=np.flatnonzero(inner(z)&(ds<=.08))
        if not len(match):
            return dict(**common,status="missing")
        if len(match)>1:
            return dict(**common,status="multiple")
        k=match.item()
        nearby=np.flatnonzero(which&(ARC*np.linalg.norm(sky-z["sky"][k],axis=1)<=.08))
        if len(nearby)!=1 or nearby.item()!=i:
            return dict(**common,status="reciprocal")
        r=z["row"][k]
        if r==a.early_best_row:
            return dict(**common,status="collision")
        common.update(early_wide=r,transport=ds[k],early_alt_score=stars["early"].loc[(a.id,r),"primary_score"])
        short=estimate(z,k,row(z,a.early_best_row))
        common.update({"early_"+k:v for k,v in short.items()})
        ok=short["n"]>=100 and short["hours"]>=3
        return dict(**common,status="paired" if ok else "coverage")


def run():
    stars={v:pd.concat([read(k+"_"+v) for k in ["stars","neighbours"]],ignore_index=True)
           .dropna(subset=["row"]).set_index(["id","row"]) for v in ["late","early"]}
    assert all(d.index.is_unique for d in stars.values())
    q=read("astrometry").query("repeat").merge(read("guide")[["id","early_best_row"]],on="id",validate="one_to_one")
    r=pd.DataFrame([compare(a,stars) for a in q.itertuples()])
    agree=r.status.eq("same")
    valid=r.status.eq("paired")
    r["difference"]=abs(r.late_delta-r.early_delta).where(valid)
    floor=1.4826*r.difference.median()
    for v in ["late","early"]:
        val=r[v+"_delta"]
        d=pd.concat([r[v+"_block"],abs(val-r[v+"_alternative"]),abs(r.late_delta-r.early_delta)],axis=1)
        r[v+"_scale"]=d.max(axis=1).clip(lower=floor).where(val.notna())
    r["floor"]=np.where(agree,np.nan,floor)
    r["measurable"]=valid&(r.late_groups>=3)
    save(r,"brightness")
    z=r[~agree&r.both]
    assert len(z)==10 and len(r)==117
    results=[]
    for label,d in [("all",z),("paired",z[z.measurable])]:
        def add(x,visit="",det=0):
            results.append(dict(sample=label,omit=visit,detector=det,n=len(x),median=x.late_delta.median(),
                median_abs=x.late_delta.abs().median(),larger=(x.late_delta.abs()>.34).sum(),
                above_scale=(x.late_delta.abs()-x.late_scale>.34).sum(),positive=(x.late_delta>0).sum()))
        add(d)
        for v in ["late","early"]:
            for det in sorted(d[v+"_det"].unique()):
                add(d[d[v+"_det"]!=det],v,det)
    totals=pd.DataFrame(results)
    save(totals,"brightness_counts")
    print(r[~agree][["id","status","both","separation","late_n","late_delta","late_scale","early_n",
                    "early_delta","early_scale","early_alt_score","floor"]].round(4).to_string(index=False))
    print(totals[totals.omit.eq("")].round(4).to_string(index=False))
    print(totals[totals.omit.ne("")].groupby("sample").median_abs.agg(["min","max"]))


if __name__=="__main__":
    run()
