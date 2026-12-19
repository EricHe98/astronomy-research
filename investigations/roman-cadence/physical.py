"""Conditional frequency errors and a physical flux check. Does either clock modulate the other?"""
from archive import series
from historical import get,LEAD
from windows import *
from modes import pair,mad,solve,epochs
from scipy.optimize import least_squares
import argparse


def extract(name,source=LEAD):
    from images import label_for,SECOND,THIRD
    assert source in (LEAD,SECOND,THIRD)
    a=read("optical").set_index("id").loc[source]
    if name=="OGLE-IV":
        t,y,e=series(source)
        keep=(e>0)&(e<=a.err_limit)&np.isfinite(t+y+e)
        t,y,e=t[keep],y[keep],e[keep]
    elif name=="OGLE-II":
        if source==LEAD:
            t,y,e=next(v for key,digest,v in get("dia2") if key==565584)
        else:
            from older_field import box
            key=next(read("targets").query("id==@source").itertuples())
            legacy={SECOND:"LMC_SC7_379278",THIRD:"LMC_SC6_558229"}[source]
            t,y,e=next(v for label,_,v in get("dia2",box(key)) if label==legacy)
        t=t-2450000
    else:
        from align import path
        with np.load(path(source,name)) as z:
            i=np.flatnonzero(z["role"]=="target").item()
            y,e=z["mag"][:,i],z["err"][:,i]
            t=read("images_"+label_for(name,source)).hjd.to_numpy()-2450000
            keep=np.isfinite(y+e)
            t,y,e=t[keep],y[keep],e[keep]
    return t,y-np.median(y),e,np.array([a.f0,a.freq])


def design(t,fg,kind,terms,combo=False):
    f,g=fg
    if kind.startswith("OGLE"):
        h=epochs(t)
        base=np.column_stack([h==k for k in np.unique(h)])
    else:
        base=np.column_stack([np.ones(len(t)),(t-t.mean())/np.ptp(t)])
    frequencies=[k*x for x,n in zip([f,g],terms) for k in range(1,n+1)]
    if combo:
        frequencies.extend([f+g,abs(g-f)])
    return np.column_stack([base]+[pair(t,u) for u in frequencies])


def local(t,y,e,fg,kind,terms):
    # Scale the local search in cycles across this observing span.
    span=np.ptp(t)
    x=lambda z:design(t,fg+z/span,kind,terms)
    w0=np.clip(np.median(e)/e,.5,2)**2
    w=w0
    start=np.zeros(2)
    for k in range(4):
        def fun(z):
            d=x(z)
            return np.sqrt(w)*(y-d@solve(d,y,w))
        result=least_squares(fun,start,bounds=(-.45,.45),xtol=2.e-10,ftol=2.e-12,
                             diff_step=2.e-5,max_nfev=100)
        start=result.x
        r=result.fun/np.sqrt(w)
        if k<3:
            limit=3*max(mad(r),np.median(e))
            w=w0*limit/np.maximum(abs(r),limit)
    cov=np.linalg.inv(result.jac.T@result.jac)*(result.fun@result.fun)/(len(t)-x(start).shape[1]-2)
    return fg+start/span,np.sqrt(np.diag(cov))/span,start


def periods(source=LEAD,prefix=""):
    rows=[]
    for survey in ["OGLE-IV","OGLE-II"]:
        t,y,e,fg=extract(survey,source)
        h=epochs(t)
        for terms in [(3,2),(2,1)]:
            best,fit,theta=local(t,y,e,fg,survey,terms)
            leave=[]
            for k in np.unique(h):
                keep=h!=k
                b,_,_=local(t[keep],y[keep],e[keep],fg,survey,terms)
                leave.append(b)
            jk=np.sqrt(len(leave)-1)*np.std(leave,axis=0)
            for i,mode in enumerate(["primary","second"]):
                rows.append(dict(survey=survey,n=len(t),seasons=len(leave),mode=mode,
                      harmonics=str(terms),target=fg[i],local=best[i],fit=fit[i],jackknife=jk[i],
                      omit_min=np.min(leave,axis=0)[i],omit_max=np.max(leave,axis=0)[i],
                      shift_cycles=theta[i],days=1/best[i]))
    p=pd.DataFrame(rows)
    head=p[p.survey=="OGLE-IV"]
    for k in ["primary","second"]:
        d=head[head["mode"]==k]
        err=max(d.fit.max(),d.jackknife.max(),np.ptp(d.local),abs(d.local-d.target).max())
        p.loc[p["mode"]==k,"adopted_IV_error"]=err
    save(p,prefix+"periods")
    print(p[["survey","mode","harmonics","local","fit","jackknife","shift_cycles","adopted_IV_error"]].round(8).to_string(index=False))


def linear(t,y,e,fg,survey,terms):
    # Relative intensity. Keep error weights independent of the observed instantaneous flux.
    flux=np.expm1(-.4*np.log(10)*y)
    x=design(t,fg,survey,terms,True)
    w0=np.clip(np.median(e)/e,.5,2)**2
    w=w0
    for i in range(4):
        b=solve(x,flux,w)
        r=flux-x@b
        if i<3:
            lim=3*max(mad(r),.4*np.log(10)*np.median(e))
            w=w0*lim/np.maximum(abs(r),lim)
    cov=np.linalg.inv(x.T@(w[:,None]*x))*(w@r**2)/(len(y)-len(b))
    return b[-4:],cov[-4:,-4:]


def combining(surveys,label):
    rows=[]
    for name in surveys:
        t,y,e,fg=extract(name)
        blocks=[epochs(t)] if name.startswith("OGLE") else [np.floor((t-t.min())*24/h) for h in [.5,2.]]
        fits=[]
        for terms in [(3,3),(2,2)]:
            b,cov=linear(t,y,e,fg,name,terms)
            jk=[]
            for h in blocks:
                leave=[]
                for group in np.unique(h):
                    p=h!=group
                    leave.append(linear(t[p],y[p],e[p],fg,name,terms)[0])
                jk.append((len(leave)-1)*np.var(leave,axis=0))
            fits.append((terms,b,cov,jk))
        for terms,b,cov,jk in fits:
            for mode,sl in [("sum",slice(0,2)),("difference",slice(2,4))]:
                v=b[sl]
                amp=np.linalg.norm(v)
                u=v/amp
                reg=np.sqrt(u@cov[sl,sl]@u)
                block=max(np.sqrt(variance[sl].sum()) for variance in jk)
                shift=np.linalg.norm(fits[0][1][sl]-fits[1][1][sl])
                floor=0 if name.startswith("OGLE") else .004*np.log(10)*.4
                uncertainty=max(reg,block,shift,floor)
                rows.append(dict(survey=name,n=len(t),harmonics=str(terms),test=mode,
                    freq=fg.sum() if mode=="sum" else abs(np.diff(fg)[0]),amplitude=amp,reg=reg,
                    block=block,model=shift,error=uncertainty,score=amp/uncertainty,passes=amp>=4*uncertainty))
    p=pd.DataFrame(rows)
    save(p,"coupling_"+label)
    print(p[["survey","harmonics","test","amplitude","error","score","passes"]].round(5).to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run",choices=["ground","early","late"])
    name=p.parse_args().run
    if name=="ground":
        periods()
        combining(["OGLE-IV","OGLE-II"],name)
    else:
        combining([name],name)
