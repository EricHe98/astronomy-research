"""Compare the absolute and fractional changes of light. Magnitude 20 is unit flux in each system."""
from archive import series
from modes import prepare,pair
from clockfit import fit
from align import path
from windows import np,pd,read,save
from counterpart_images import FOUR

FACTOR=np.log(10)/2.5


def stats(x,y,w):
    # All designs end with the primary cosine and sine. Baseline intensity is
    # the mean of the fitted zero points, with the same sampling as the data.
    m=x*np.sqrt(w[:,None])
    b,_,rank,s=np.linalg.lstsq(m,y*np.sqrt(w),rcond=1.e-9)
    if rank<len(b) or len(y)<=len(b) or s[0]/s[-1]>1.e5:
        return None
    rss=w@(y-x@b)**2
    cov=np.linalg.inv(m.T@m)*rss/(len(y)-len(b))
    return b,np.sqrt(np.trace(cov[-2:,-2:]))


def summary(x,y,w,unit,visit,zero,floor):
    def fit_one(use):
        a=x[use]
        # Omit the now empty season or group intercepts.
        a=a[:,np.any(a!=0,axis=0)]
        r=stats(a,y[use],w[use])
        if r is None:
            return None
        b,reg=r
        mean=(a[:,:-8]@b[:-8]).mean() if zero else b[0]
        return b[-2:],mean,reg
    b,mean,reg=fit_one(np.ones(len(w),bool))
    assert mean>0
    drop=[fit_one(unit!=k) for k in np.unique(unit)]
    complete=len(drop)>1 and all(d is not None for d in drop)
    se=np.nan
    if complete:
        se=np.sqrt((len(drop)-1)*np.var([d[0] for d in drop],axis=0).sum())
    amp=np.linalg.norm(b)
    scale=max(reg,se,mean*floor*FACTOR) if complete else np.nan
    return {visit+"_"+key:val for key,val in dict(n=len(y),groups=len(drop),base=mean,
             mag=20-np.log(mean)/FACTOR,change=amp,fraction=amp/mean,reg=reg,
             jk=se,scale=scale,err=scale/mean,complete=complete).items()}


def ground(a):
    t,m,e=series(a.id)
    info,data=prepare(t,m,e,a.f)
    use=np.isfinite(t+m+e)&(e>0)&(e<=info["err_limit"])
    m=m[use][np.argsort(t[use])]
    t,y,h,_,w,_=data
    np.testing.assert_allclose(m-np.median(m),y)
    x=np.column_stack([*((h==k).astype(float) for k in np.unique(h)),
                        *(pair(t,f) for f in (2*a.f,3*a.f,a.g,a.f))])
    return summary(x,np.exp((20-m)*FACTOR),w,h,"I",True,0.)


def space(a,visit):
    with np.load(path(a.id,visit)) as z:
        i=np.flatnonzero(z["row"]==getattr(a,visit+"_best_row")).item()
        t,m,e=z["time"],z["mag"][:,i],z["err"][:,i]
        flux=z["flux"][:,i]*np.exp(FACTOR*(z["zp"]+20-31.4))
    u=np.isfinite(m+e+flux)
    x,_,w,_=fit(t[u],m[u],e[u],a.f,a.g)
    x=x[:,[0,1,4,5,6,7,8,9,2,3]]
    return summary(x,flux[u],w,np.flatnonzero(u)//108,visit,False,getattr(a,visit+"_error"))


def run():
    h=read("guide").merge(read("primary_checks").query("role=='optical'")[["id","f","g"]],on="id")
    h=h.merge(read("reviewed_positions")[["id","robust","late_error","early_error"]],on="id")
    h=h.merge(read("counterpart_phases")[["id","named"]],on="id")
    assert len(h)==h.id.nunique()==117
    rows=[]
    for a in h.itertuples():
        rows.append(dict(id=a.id,proposal=a.id in FOUR,det=a.late_det,robust=a.robust,named=a.named,
                         control=a.robust and a.named and a.late_sep<=.15,sep=a.late_sep,
                         **ground(a),**space(a,"late"),**space(a,"early")))
    q=pd.DataFrame(rows)
    assert q.control.sum()==52 and q.proposal.sum()==4
    q["late_error"]=np.maximum(q.late_err,abs(q.late_fraction-q.early_fraction))
    q["late_absolute_error"]=np.maximum(q.late_scale,abs(q.late_change-q.early_change))
    q["relative"]=q.I_fraction/q.late_fraction
    q["variable"]=q.I_change/q.late_change
    q["mean_ratio"]=q.I_base/q.late_base
    for name,ek,ei in [("relative",q.late_error/q.late_fraction,q.I_err/q.I_fraction),
                       ("variable",q.late_absolute_error/q.late_change,q.I_scale/q.I_change)]:
        q[name+"_error"]=q[name]*np.hypot(ek,ei)
    save(q,"intensity")
    stats=[]
    for omit in [0]+sorted(q.det.unique()):
        for label,sel in [("close",q.control),("named",q.named&q.robust),("proposed",q.proposal),
                          ("other",~q.proposal&~q.named)]:
            p=q[sel&q.det.ne(omit)]
            for key in ["relative","variable","mean_ratio"]:
                v=p[key]
                stats.append(dict(subset=label,omitted=omit,key=key,n=len(v),median=v.median(),
                                  mean=v.mean(),std=v.std(),mad=1.4826*np.median(abs(v-v.median()))))
    d=pd.DataFrame(stats)
    save(d,"intensity_distribution")
    print(q.loc[q.proposal,["id","I_fraction","I_err","late_fraction","late_error","early_fraction",
                            "relative","relative_error","variable","variable_error","mean_ratio"]].round(4).to_string(index=False))
    print(d[(d.omitted==0)&d.subset.isin(["close","named"])].round(4).to_string(index=False))


if __name__=="__main__":
    run()
