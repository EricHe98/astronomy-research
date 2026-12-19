"""How much of the resolved pulse still appears in the OGLE reference light?"""
from additional_forecast import measure,factor
from counterpart_maps import reference
from counterpart_images import FOUR
from catalogues import visits
from align import Field,REASONS
from windows import np,pd,read,save,C,sha256
from clockfit import pair
from intensity import stats,FACTOR


def component(t,flux,groups,waves=3):
    _,inv=np.unique(groups,return_inverse=True)
    x=np.column_stack([np.eye(max(inv)+1)[inv],*(pair(t,j) for j in range(waves,0,-1))])
    result=stats(x,flux,np.ones(len(t)))
    if result is None:
        return None
    b,se=result
    baseline=np.mean(b[inv])
    if baseline<=0:
        return None
    return b[-2:]/baseline,se/baseline,baseline


def record(q,mag,f,base,detail):
    out={**base,"fit":False,"amplitude":np.nan,"reg":np.nan,"testable":False}
    if len(q)<4:
        return out,[]
    t=(q.hjd.to_numpy()-2461300.)*f
    u=np.exp(FACTOR*(20-mag))
    group,_=factor(q,("program","sca"))
    main=component(t,u,group)
    if main is None:
        return out,[]
    vec,err,avg=main
    out.update(fit=True,amplitude=np.linalg.norm(vec),reg=err,baseline=avg,cosine=vec[0],sine=vec[1],
               detectors=q.sca.nunique(),dates=q.date.nunique(),programmes=q.program.nunique())
    if not detail:
        return out,[]
    regressions=[("program_only",q.program.to_numpy(),3),("sinusoid",group,1)]
    changes=[]
    for label,h,w in regressions:
        r=component(t,u,h,w)
        out[label]=np.nan if r is None else np.linalg.norm(r[0])
        changes.append(np.nan if r is None else np.linalg.norm(r[0]-vec))
    out["model_change"]=np.max(changes)
    scales=[err,out["model_change"]]
    drops=[]
    for key in ("program","sca","date"):
        ids=q[key].to_numpy()
        if len(set(ids))<2:
            continue
        trials=[]
        for z in sorted(set(ids)):
            take=ids!=z
            result=component(t[take],u[take],group[take]) if take.any() else None
            v=result[0] if result is not None else np.full(2,np.nan)
            trials.append(v)
            drops.append(dict(id=base["id"],row=base["row"],role=base["role"],kind=key,omitted=z,
                              n=take.sum(),fit=result is not None,amplitude=np.linalg.norm(v),
                              cosine=v[0],sine=v[1]))
        se=np.sqrt((len(trials)-1)*np.var(trials,axis=0).sum())
        out[key+"_jk"]=se
        scales.append(se)
    out["error"]=np.max(scales)
    out["testable"]=np.isfinite(out["error"])
    return out,drops


def common_ratio(z,t,pulse,rival):
    a,b=z["mag"][:,[pulse,rival]].T
    good=np.isfinite(a+b)
    q=t[good].copy()
    result=dict(common=int(good.sum()),shared=q.sca.nunique(),ratio=np.nan,ratio_error=np.nan)
    if not len(q):
        return result
    q["ratio"]=np.exp(FACTOR*(a[good]-b[good]))
    ratio=q.ratio.median()
    # Use observed inter-unit scatter, without dividing by the square root of the count.
    scales=[1.4826*np.median(abs(q.ratio-ratio))]
    for key in ("program","sca","date"):
        group=q.groupby(key).ratio.median()
        if len(group)>1:
            scales.append(np.sqrt(np.mean((group-ratio)**2)))
    return dict(result,ratio=ratio,ratio_error=max(scales))


def compare(a,z,t,ground):
    data=[]
    omissions=[]
    series=[]
    main=np.flatnonzero(z["role"]=="pulse").item()
    label=reference(a,"late")[2]["row"]
    rival=np.flatnonzero(z["row"]==label).item()
    for j,role in enumerate(z["role"]):
        if role=="cal":
            continue
        mag=z["mag"][:,j]+31.4
        ok=np.isfinite(mag)
        core=dict(id=a.id,row=z["row"][j],role=role,rival=j==rival,n=ok.sum())
        core.update(dict(zip(REASONS,np.bincount(z["code"][:,j],minlength=len(REASONS)))))
        assert core["used"]==core["n"]
        row,drops=record(t[ok],mag[ok],24/a.period_h,core,role!="control")
        data.append(row)
        omissions.extend(drops)
        if role!="control":
            for k in np.flatnonzero(ok):
                series.append(dict(id=a.id,name=t.name.iloc[k],row=core["row"],role=role,
                                   rival=j==rival,relative_mag=mag[k],hjd=t.hjd.iloc[k]))
    scores=pd.DataFrame(data)
    r=scores[scores.role.eq("pulse")].iloc[0]
    scores["similar"]=scores.n.ge(.8*r.n)&scores.fit
    controls=scores[scores.role.eq("control")&scores.similar]
    others=scores[~scores.role.eq("pulse")&scores.similar]
    field=np.sqrt(np.mean(controls.amplitude**2))
    peak=others.amplitude.max()
    adequate=bool(r.fit and r.n>=20 and r.detectors>=3 and len(controls)>=20)
    stable=bool(adequate and r.testable)
    scale=max(r.error,field) if stable else np.nan
    comp=common_ratio(z,t,main,rival)
    blend=r.amplitude/(1+comp["ratio"])
    blend_error=np.hypot(scale,blend*comp["ratio_error"])/(1+comp["ratio"])
    info=dict(**r.to_dict(),**comp,adequate=adequate,stable=stable,controls=len(controls),
              others=len(others),field_error=field,maximum=peak,unique=r.amplitude>peak,
              scale=scale,blend=blend,blend_error=blend_error,ground=ground.I_fraction,
              ground_err=ground.I_err,difference=r.amplitude-ground.I_fraction)
    for p in (20,40):
        err=np.linalg.norm([scale,ground.I_err,.01*p*r.amplitude])
        info["scale"+str(p)]=err
        info["score"+str(p)]=info["difference"]/err
        info["suggestive"+str(p)]=bool(stable and info["unique"] and info["difference"]>2*err)
    return info,scores,pd.DataFrame(omissions),pd.DataFrame(series)


def run():
    times=read("red_times")
    v=visits().query("date=='late' and step==0").set_index("sca")
    g=read("guide").set_index("id").loc[FOUR].reset_index()
    ground=read("intensity").set_index("id")
    summary=[]
    records=[[],[],[],[]]
    for a in g.itertuples():
        t=times[times.id.eq(a.id)].sort_values("hjd").reset_index(drop=True)
        t["fileSetName"]=t.name
        z,meta=measure(a.id,t,Field(v.loc[a.late_det]),a)
        out,scores,drops,series=compare(a,z,t,ground.loc[a.id])
        code=C/("red_codes_"+a.id[-5:]+".npy")
        np.save(code,z["code"][:,z["role"]!="cal"])
        out["codes_sha256"]=sha256(code.read_bytes()).hexdigest()
        summary.append(out)
        for dst,df in zip(records,[meta,scores,drops,series]):
            dst.append(df)
    for name,parts in zip(["catalogues","scores","omissions","series"],records):
        save(pd.concat(parts,ignore_index=True),"red_"+name)
    d=pd.DataFrame(summary)
    save(d,"red_results")
    print(d[["id","n","detectors","amplitude","scale","ground","ground_err","ratio","ratio_error",
             "blend","maximum","stable","score20","score40","suggestive20"]].round(4).to_string(index=False))
    print(d[["id","reg","field_error","model_change","program_jk","date_jk","sca_jk",
             "controls","common","shared"]].round(4).to_string(index=False))


if __name__=="__main__":
    run()
