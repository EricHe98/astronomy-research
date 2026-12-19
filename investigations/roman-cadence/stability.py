"""Adversarial timing checks. Allow severe jitter, a 108-scan pattern and an alternate visit list."""
from align import *
from clockfit import design,fit,solve,SID
from images import LEAD


def terms(ep):
    # Second moments of the reported pointing ellipse. Coordinate rotation is a change of basis.
    a=np.deg2rad(ep.jitter_position_angle.values)*2
    major,minor=ep.jitter_major.values,ep.jitter_minor.values
    A=major**2+minor**2
    B=major**2-minor**2
    h=np.column_stack([A,B*np.cos(a),B*np.sin(a),major,minor])
    return (h-h.mean(axis=0))/h.std(axis=0)


def remove(y,x,t,cycle,w):
    """Weighted within-pointing means. Do this anew for each omitted cycle."""
    times=np.unique(cycle)
    a=np.zeros((len(times),len(t)))
    a[np.searchsorted(times,cycle),np.arange(len(t))]=w
    a/=a.sum(axis=1,keepdims=True)
    ids=np.searchsorted(times,cycle)
    return y-(a@y)[ids],x-(a@x)[ids]


def evaluate(t,y,e,f,g,point,step,kind):
    x,b,w,r=fit(t,y,e,f,g)
    if kind in ("jitter","both"):
        x=np.column_stack([x,point])
    phases=step%108
    def one(ok,daily=0):
        a=x[ok].copy()
        if daily:
            a[:,8:10]=design(t[ok],f,g+SID*daily)[:,8:10]
        z=y[ok]
        wt=w[ok]
        n=len(z)
        if kind in ("cycle","both"):
            z,a=remove(z,a,t[ok],phases[ok],wt)
            a[:,0]=0.
            n-=len(np.unique(phases[ok]))-1
        beta=solve(a,z,wt)
        full=wt@(z-a@beta)**2
        null=np.delete(a,[8,9],axis=1)
        gain=wt@(z-null@solve(null,z,wt))**2-full
        cov=np.linalg.pinv(a.T@(wt[:,None]*a))*(full/max(1,n-a.shape[1]))
        singular=np.linalg.svd(a[:,1:],compute_uv=False)
        return beta,cov,gain,singular[0]/singular[-1]
    incl=np.ones(len(t),bool)
    b,cov,gain,cond=one(incl)
    gains={f"relative{k:+d}":one(incl,k)[2]/gain for k in [-2,-1,1,2]}
    out=dict(n=len(t),duration_h=np.ptp(t)*24,condition=cond,**gains)
    for key,j in [("primary",2),("second",8)]:
        a=b[j:j+2]
        u=a/np.linalg.norm(a)
        out[key]=np.linalg.norm(a)
        out[key+"_cos"]=a[0]
        out[key+"_sin"]=a[1]
        out[key+"_reg"]=np.sqrt(u@cov[j:j+2,j:j+2]@u)
    for label,h in [("half",np.floor(t*48)),("two",np.floor(t*12)),("cycle",step//108)]:
        if len(np.unique(h))<3:
            continue
        b1=[one(h!=i)[0] for i in np.unique(h)]
        err=np.var(b1,axis=0)*(len(b1)-1)
        for key,j in [("primary",2),("second",8)]:
            out[key+"_"+label]=np.sqrt(err[j:j+2].sum())
    return out


def run(block):
    q=read("visits")
    obs=q[q.date==block].sort_values("step")
    opt=read("optical").set_index("id").loc[LEAD]
    with np.load(path(LEAD,block)) as z:
        j=np.flatnonzero(z["role"]=="target").item()
        y,e,t=z["mag"][:,j],z["err"][:,j],z["time"]
    assert len(t)==len(obs)
    q=terms(obs)
    assert np.isfinite(q).all()
    full=np.isfinite(y+e)
    entries=[]
    for k,sel in [("all",full),("listed",full&obs.listed.values),
                  ("below20",full&(obs.jitter_major.values<20)),("jitter",full),
                  ("cycle",full),("both",full)]:
        if block=="early" and k in ("listed","cycle","both"):
            continue
        if sel.sum()<45:
            entries.append(dict(visit=block,model=k,n=sel.sum()))
            continue
        result=evaluate(t[sel],y[sel],e[sel],opt.f0,opt.freq,q[sel],obs.step.values[sel],k)
        for label in ["primary","second"]:
            ref=entries[0] if entries else result
            result[label+"_shift"]=np.hypot(*[result[label+c]-ref[label+c] for c in ["_cos","_sin"]])
        entries.append(dict(visit=block,model=k,**result))
    p=pd.DataFrame(entries)
    save(p,"stability_"+block)
    print(p[["model","n","primary","second","second_reg","second_half","second_two",
             "second_shift","relative-1","relative+1"]].round(5).to_string(index=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("block",choices=["early","late"])
    run(parser.parse_args().block)
