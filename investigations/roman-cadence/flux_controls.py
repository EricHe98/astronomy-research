"""Repeat the local noise and control comparison at each selected star's measured brightness."""
from hashlib import sha256
from align import path,Field,visits,ARC
from clockfit import assess,score,empirical
from windows import pd,np,read,save,unit,C


def setup(a,v,field,n):
    with np.load(path(a.id,v)) as z:
        assert z["anchor"]==0 and z["inside"].all() and len(z["time"])==n
        m=z["row"]==getattr(a,v+"_best_row")
        value=np.nanmedian(z["flux"][:,m])
        dist=np.linalg.norm(field.sky-unit(a.ra,a.dec),axis=1)*ARC
        pool=np.flatnonzero((dist>2)&(dist<40)&(field.code==0)&
                             ~np.isin(field.row,z["row"][z["role"]=="cal"]))
        delta=np.abs(np.log(field.flux[pool]/value))
        order=np.argsort(delta,kind="stable")
        sel=pool[order[delta[order]<=np.log(1.5)][:256]]
        # Resolve duplicate matches against the other references too.
        extra=z["sky"][~np.isin(z["row"],field.row[sel])]
        width=len(sel)
        return dict(a=a,flux=value,sky=np.vstack([field.sky[sel],extra]),row=field.row[sel],
                    old=np.isin(field.row[sel],z["row"][z["role"]=="control"]),
                    t=z["time"],zp=z["zp"],shift=z["shift"],reference=field.flux[sel],
                    mag=np.full((n,width),np.nan),err=np.full((n,width),np.nan))


def project(z,field,i):
    if not np.isfinite(z["zp"][i]):
        return
    d,r=field.tree.query(z["sky"]+z["shift"][i],k=2)
    d*=ARC
    w=len(z["row"])
    idx=r[:,0]
    counts=np.bincount(idx[d[:,0]<=.08],minlength=len(field.row))
    ok=((d[:,0]<=.08)&(d[:,1]>.08)&(counts[idx]==1)&(field.code[idx]==0))[:w]
    j=idx[:w][ok]
    z["mag"][i,ok]=-2.5*np.log10(field.flux[j])-z["zp"][i]
    z["err"][i,ok]=2.5/np.log(10)*field.err[j]/field.flux[j]


def finish(z,v,folder):
    a=z["a"]
    tests=[]
    for j,r in enumerate(z["row"]):
        y=z["mag"][:,j]
        if np.isfinite(y).any():
            y=y-np.nanmedian(y)
        d=assess(z["t"],y,z["err"][:,j],a.f,a.g)
        tests.append(dict(row=int(r),overlap=z["old"][j],flux=z["reference"][j],**d))
    keep=[d for d in tests if d["status"]=="fit" and d["n"]>=.8*len(z["t"])]
    noise=empirical(pd.DataFrame(keep))
    for d in tests:
        score(d,noise)
    n,h,cut=(400,16,6) if v=="late" else (100,3,4)
    pool=[d for d in keep if "primary_score" in d and d["n"]>=n and d["hours"]>=h]
    biggest=max((d["primary_score"] for d in pool),default=np.nan)
    old=getattr(a,v+"_controls_max")
    rival=getattr(a,v+"_runner")
    strength=a.weakest if v=="late" else a.early_primary
    err=max(a.error if v=="late" else a.early_primary_err,noise["primary_noise"])
    value=strength/err
    passed=bool(pool and value>=cut and value>max(old,biggest) and
                (not np.isfinite(rival) or value>=2*rival))
    data=pd.DataFrame(tests).to_csv(index=False,float_format="%.12g",lineterminator="\n").encode()
    (folder/f"{a.id}-{v}.csv").write_bytes(data)
    return dict(id=a.id,visit=v,ref=z["flux"],total=len(tests),overlap=int(z["old"].sum()),
                **noise,eligible=len(pool),high=sum(d["primary_score"]>=cut for d in pool),
                maximum=biggest,old_max=old,runner=rival,amplitude=strength,error=err,
                revised=value,passes=passed,sha256=sha256(data).hexdigest())


def run():
    p=read("guide").merge(read("positions")[["id","late_controls_max","early_controls_max"]],
                          on="id",validate="one_to_one")
    opt=read("primary_checks").query("role=='optical'")
    p=p.merge(opt[["id","f","g","weakest","period_scale"]],on="id",validate="one_to_one")
    frames=visits()
    folder=C/"flux_controls"
    folder.mkdir(exist_ok=True)
    out=[]
    for v in ("late","early"):
        for det,q in p.groupby(v+"_det"):
            b=frames[(frames.date==v)&(frames.sca==det)].sort_values("step")
            assert len(b)==(648 if v=="late" else 216)
            for i,t in enumerate(b.itertuples()):
                field=Field(t)
                if not i:
                    systems=[setup(a,v,field,len(b)) for a in q.itertuples()]
                for z in systems:
                    project(z,field,i)
            out.extend(finish(z,v,folder) for z in systems)
            print(v,det,len(out),flush=True)
    d=pd.DataFrame(out).sort_values(["id","visit"])
    save(d,"flux_controls")
    keep=["id","both","lost_repeat","comparison","matched_both","changed_detector","late_det","early_det",
          "max_drift","period_scale","any_consistent"]
    q=p[keep].copy()
    for v in ("late","early"):
        x=d[d.visit.eq(v)].set_index("id")[["passes","revised","error","eligible"]]
        q=q.join(x.add_prefix(v+"_"),on="id",validate="one_to_one")
    q["updated_scale"]=np.sqrt(q.period_scale**2+.001**2+
                   (q.late_revised**-2+q.early_revised**-2)/(2*np.pi)**2)
    q["robust"]=q.both&q.early_passes&q.late_passes&(q.updated_scale<.05)
    pairs=read("brightness")
    q=q.merge(pairs[["id","status","late_delta","early_delta"]],on="id",validate="one_to_one")
    q["different"]=q.status.ne("same")
    assert len(q)==117 and len(d)==234
    save(q,"reviewed_positions")
    print(q[q.both&~q.robust][["id","late_revised","early_revised","updated_scale","different"]].round(4))
    print(q.groupby(["lost_repeat","different"])[["both","robust"]].sum())


if __name__=="__main__":
    run()
