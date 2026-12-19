"""Measure the four preselected stars at earlier epochs. Compare with every neighbour and control."""
import warnings
from align import align,Field,REASONS,path
from catalogues import visits,ARC
from windows import read,save,pd,np,C,sha256
from counterpart_images import FOUR


def references(key,first,guide,n):
    with np.load(path(key,"late")) as z:
        cal=z["role"]=="cal"
        use=cal&(np.isfinite(z["flux"]).sum(axis=0)>=.8*len(z["time"]))
        ix=z["row"][use]
        refs=np.full(len(first.row),np.nan)
        refs[np.searchsorted(first.row,ix)]=np.nanmedian(-2.5*np.log10(z["flux"][:,use]),axis=0)
        centre=np.isin(z["role"],["near","target"])
        inner=z["row"][centre]
        target=guide.late_best_row
        assert target in inner
        # The same set as the long-visit flux-matched check, including variable stars.
        controls=pd.read_csv(C/"flux_controls"/(key+"-late.csv")).row.to_numpy()
        rows=np.r_[inner,controls,z["row"][cal]]
        assert len(rows)==len(np.unique(rows))
        indices=np.searchsorted(first.row,rows)
        np.testing.assert_array_equal(first.row[indices],rows)
        roles=np.repeat(["near","control","cal"],[len(inner),len(controls),cal.sum()]).astype("<U8")
        roles[rows==target]="pulse"
        shape=n,len(rows)
        return dict(sky=first.sky[indices],role=roles,row=rows,reference=refs[indices],
                    flux=np.full(shape,np.nan),error=np.full(shape,np.nan),code=np.ones(shape,"u1"),
                    match=np.full(shape,np.nan),shift=np.full((n,3),np.nan),shift_n=np.zeros(n,int),
                    inside=np.ones(n,bool))


def measure(key,t,first,guide):
    z=references(key,first,guide,len(t))
    frames=[]
    for i,a in enumerate(t.itertuples()):
        field=Field(a)
        align(z,field,i)
        frames.append(dict(id=key,name=a.fileSetName,program=a.program,sca=a.sca,n=field.n,
                          retained=len(field.row),sha256=field.digest,shift_n=z["shift_n"][i],
                          shift_arcsec=np.linalg.norm(z["shift"][i])*ARC))
    mag=-2.5*np.log10(z["flux"])
    diff=mag-z["reference"]
    ncal=np.isfinite(diff).sum(axis=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        zp=np.nanmedian(diff,axis=1)
    zp[ncal<12]=np.nan
    z["code"][(z["code"]==0)&~np.isfinite(zp[:,None])]=6
    mag-=zp[:,None]
    info=pd.DataFrame(frames)
    info["ncal"]=ncal
    info["zp"]=zp
    z["mag"]=mag
    return z,info


def prediction(a,t):
    origin=read("images_late").hjd.iloc[0]
    gap=t.hjd.to_numpy()-origin
    p=a.period_h/24
    def wave(f,phase,amp):
        return amp*np.cos(2*np.pi*(gap*f-phase))
    base=wave(a.f,a.all_phase,a.all_primary)
    variants={"pointing":wave(a.f,a.cycle_phase,a.cycle_primary)}
    for k,label in [(-1,"minus"),(1,"plus")]:
        variants["period_"+label]=wave(1/(p+k*a.period_err_s/86400),a.all_phase,a.all_primary)
        variants["time_"+label]=wave(a.f,a.all_phase+k*10*a.f/86400,a.all_primary)
    return base,variants


def factor(frame,labels):
    vals=frame[list(labels)].astype(str).agg("/".join,axis=1)
    return pd.factorize(vals,sort=True)


def centre(x,group):
    total=np.bincount(group,weights=x)
    count=np.bincount(group)
    return x-total[group]/count[group]


def projection(x,y,group):
    u,v=centre(x,group),centre(y,group)
    power=u@u
    slope=u@v/power if power>1.e-10 else np.nan
    return slope,power,u,v


def result(z,j,t,x,variants,detail):
    y=z["mag"][:,j]
    ok=np.isfinite(y)
    groups=("program","sca")
    out=dict(row=int(z["row"][j]),role=z["role"][j],n=int(ok.sum()),slope=np.nan,leverage=0.,
             informative=0,spread=0.,omissions_ok=False,min_drop=np.nan,minimum_gain=np.nan)
    out.update(dict(zip(REASONS,np.bincount(z["code"][:,j],minlength=len(REASONS)))))
    assert out["n"]==out["used"] and sum(out[k] for k in REASONS)==len(t)
    if not ok.any():
        return out,[],[]
    q=t[ok]
    y=y[ok]
    g,_=factor(q,groups)
    b,power,u,v=projection(x[ok],y,g)
    out.update(slope=b,leverage=power,spread=np.std(u),days=q.date.nunique(),
               informative=q.loc[np.abs(u)>1.e-6,"date"].nunique(),programmes=q.program.nunique(),
               detectors=q.sca.nunique(),null=np.mean(v**2),forecast=np.mean((v-u)**2),
               reverse=np.mean((v+u)**2))
    drops=[]
    rows=[]
    if not detail:
        return out,drops,rows
    for k,h in enumerate(q.itertuples()):
        rows.append(dict(name=h.name,row=out["row"],role=out["role"],mag=y[k]+31.4,
                  prediction=x[ok][k],centred=u[k],measured=v[k],program=h.program,sca=h.sca,date=h.date,hjd=h.hjd))
    if not np.isfinite(b):
        return out,drops,rows
    dof=len(u)-len(np.unique(g))-1
    out["reg"]=np.sqrt(np.sum((v-b*u)**2)/dof/power) if dof>0 else np.nan
    out["offset_change"]=0.
    out["minimum_gain"]=out["null"]-out["forecast"]
    for k,cols in [("programme",("program",)),("night",("program","date","sca"))]:
        h,_=factor(q,cols)
        s,_,xx,yy=projection(x[ok],y,h)
        gain=np.mean(yy**2-(yy-xx)**2)
        out[k+"_slope"]=s
        out[k+"_gain"]=gain
        out["offset_change"]=np.maximum(out["offset_change"],abs(s-b))
        out["minimum_gain"]=np.minimum(out["minimum_gain"],gain)
    for name,test in variants.items():
        out[name]=projection(test[ok],y,g)[0]
    out["forecast_change"]=np.max([abs(out[name]-b) for name in variants])
    out["omissions_ok"]=True
    out["min_drop"]=np.inf
    for label in ["date","program","sca"]:
        values=q[label].to_numpy()
        if len(np.unique(values))==1:
            continue
        slopes=[]
        for r in sorted(np.unique(values)):
            take=values!=r
            s,p,_,_=projection(x[ok][take],y[take],g[take])
            drops.append(dict(row=out["row"],role=out["role"],kind=label,omitted=r,n=int(take.sum()),
                              slope=s,leverage=p))
            slopes.append(s)
        out[label+"_jk"]=np.sqrt((len(slopes)-1)*np.var(slopes))
        if not np.isfinite(slopes).all():
            out["omissions_ok"]=False
        out["min_drop"]=np.minimum(out["min_drop"],np.min(slopes))
    if out["min_drop"]==np.inf:
        out["min_drop"]=np.nan
    return out,drops,rows


def evaluate(z,t,a):
    x,variants=prediction(a,t)
    fits=[]
    omitted=[]
    series=[]
    for j,role in enumerate(z["role"]):
        if role=="cal":
            continue
        d,drops,rows=result(z,j,t,x,variants,role!="control")
        fits.append(dict(id=a.id,**d))
        omitted.extend(dict(id=a.id,**r) for r in drops)
        series.extend(dict(id=a.id,**r) for r in rows)
    q=pd.DataFrame(fits)
    r=q[q.role.eq("pulse")].iloc[0]
    q["comparable"]=(q.leverage>=.5*r.leverage)&(q.n>=.8*r.n)&np.isfinite(q.slope)
    c=q[q.role.eq("control")&q.comparable]
    other=q[q.role.eq("near")&q.comparable]
    error=np.sqrt(np.mean(c.slope**2))
    terms=["reg","date_jk","program_jk","sca_jk","offset_change","forecast_change"]
    scale=max([error]+[r[k] for k in terms if k in r and np.isfinite(r[k])])
    if not r.omissions_ok:
        scale=np.nan
    sufficient=r.n>=20 and r.informative>=3 and r.spread>=.015 and len(c)>=20
    peak=q[q.comparable&~q.role.eq("pulse")].slope.max()
    passed=bool(sufficient and r.omissions_ok and r.min_drop>0 and r.slope>3*scale and
                r.slope>peak and r.minimum_gain>0)
    contrary=bool(sufficient and r.slope<=0 and scale<.2 and r.omissions_ok)
    summary=dict(**r.to_dict(),controls=len(c),neighbours=len(other),maximum=peak,field_error=error,
                 scale=scale,adequate=sufficient,passed=passed,contradiction=contrary)
    return summary,q,pd.DataFrame(omitted),pd.DataFrame(series)


def run():
    g=read("guide").merge(read("primary_checks").query("role=='optical'")[
        ["id","f","all_phase","all_primary","cycle_phase"]],on="id",validate="one_to_one")
    g=g.set_index("id").loc[FOUR].reset_index()
    times=read("additional_times")
    v=visits().query("date=='late' and step==0").set_index("sca")
    results=[]
    tables=[[],[],[],[]]
    for a in g.itertuples():
        t=times[times.id.eq(a.id)].sort_values("hjd").reset_index(drop=True)
        t["fileSetName"]=t.name
        first=Field(v.loc[a.late_det])
        z,info=measure(a.id,t,first,a)
        summary,allrows,drops,measurements=evaluate(z,t,a)
        results.append(summary)
        for dst,b in zip(tables,[info,allrows,drops,measurements]):
            dst.append(b)
        # Every exposure / reference-row outcome, including failures, remains reproducible.
        matrix=np.asarray(z["code"][:,z["role"]!="cal"],dtype="u1")
        out=C/("additional_codes_"+a.id[-5:]+".npy")
        np.save(out,matrix)
        summary["codes_sha256"]=sha256(out.read_bytes()).hexdigest()
    for tag,v in zip(["catalogues","scores","omissions","series"],tables):
        save(pd.concat(v,ignore_index=True),"additional_"+tag)
    d=pd.DataFrame(results)
    save(d,"additional_results")
    print(d[["id","n","informative","detectors","programmes","spread","slope","forecast","null",
             "minimum_gain","min_drop","controls","maximum","field_error","scale","passed","contradiction"]]
          .round(5).to_string(index=False))
    print(d[["id","reg","date_jk","program_jk","sca_jk","forecast_change","offset_change",
             "programme_slope","night_slope"]].round(5).to_string(index=False))


if __name__=="__main__":
    run()
