"""Unwindowed residual checks for 08375. Use the frozen frequencies in all reported tests."""
from physical import extract,LEAD,epochs,mad,solve
from stability import terms,remove
from align import path
from clockfit import pair,FLOOR,SID
from windows import *
import argparse

STRUCTURE={"sines":["f","g"],"screen":["f","2f","3f","g"],
           "harmonics":["f","2f","3f","g","2g","3g"],
           "pair2":["f","2f","g","2g","sum","difference"],
           "coupled":["f","2f","3f","g","2g","3g","sum","difference"]}


def model(name,mode,policy,source=LEAD,frequencies=None):
    t,y,e,fg=extract(name,source)
    if frequencies is not None:
        fg=frequencies
    t=t-t.mean() if not name.startswith("OGLE") else t
    f,g=fg
    freq={"f":f,"g":g,"2f":2*f,"2g":2*g,"3f":3*f,"3g":3*g,"sum":f+g,"difference":g-f}
    if mode=="third_order":
        freq.update({"2f+g":2*f+g,"2g+f":2*g+f,"2f-g":2*f-g,"2g-f":2*g-f})
    if name.startswith("OGLE"):
        season=epochs(t)
        base=np.column_stack([season==i for i in np.unique(season)])
        groups={"season":season}
        step=None
        t=t-t.mean()
    else:
        with np.load(path(source,name)) as z:
            good=np.isfinite(z["mag"][:,z["role"]=="target"]).ravel()
        info=read("visits")
        info=info[info.date==name].sort_values("step").iloc[good]
        step=info.step.to_numpy()
        base=np.column_stack([np.ones(len(t)),(t-t.min())/np.ptp(t)])
        if policy in ("jitter","cycle"):
            base=np.column_stack([base,terms(info)])
        groups={"half":np.floor((t-t.min())*48),"two":np.floor((t-t.min())*12)}
        if name=="late":
            groups["repeat"]=step//108
    flux=np.expm1(-.4*np.log(10)*y)
    labels=STRUCTURE["coupled"]+["2f+g","2g+f","2f-g","2g-f"] if mode=="third_order" else STRUCTURE[mode]
    x=np.column_stack([base]+[pair(t,freq[a]) for a in labels])
    w0=np.ones(len(e)) if policy=="equal" else np.clip(np.median(e)/e,.5,2.)**2

    def solve_block(use):
        yy,xx,ww=flux[use],x[use],w0[use]
        w=ww
        for i in range(4):
            if policy=="cycle":
                left,mat=remove(yy,xx,t[use],step[use]%108,w)
                mat[:,0]=0
            else:
                left,mat=yy,xx
            b=solve(mat,left,w)
            residual=left-mat@b
            lim=3*max(mad(residual),.4*np.log(10)*np.median(e[use]))
            if i<3:
                w=ww*lim/np.maximum(abs(residual),lim)
        df=len(left)-mat.shape[1]-(107 if policy=="cycle" else 0)
        cov=np.linalg.pinv(mat.T@(w[:,None]*mat))*(w@residual**2)/df
        return b,cov,residual,w
    b,cov,r,w=solve_block(np.ones(len(t),bool))
    omit={}
    for label,group in groups.items():
        beta=[solve_block(group!=k)[0] for k in np.unique(group)]
        omit[label]=np.var(beta,axis=0)*(len(beta)-1)
    stats=[]
    for j,component in enumerate(labels):
        sl=slice(base.shape[1]+2*j,base.shape[1]+2*j+2)
        v=b[sl]
        amp=np.linalg.norm(v)
        u=v/amp
        reg=np.sqrt(u@cov[sl,sl]@u)
        errors={k:np.sqrt(a[sl].sum()) for k,a in omit.items()}
        error=max(reg,*errors.values(),.0 if name.startswith("OGLE") else FLOOR*np.log(10)*.4)
        stats.append(dict(data=name,model=mode,weight=policy,n=len(t),rms=np.std(r),scatter=mad(r),
                          component=component,frequency=freq[component],cosine=v[0],sine=v[1],
                          amplitude=amp,reg=reg,**errors,error=error,score=amp/error))
    return stats,(t,flux,x,w,b,r,base.shape[1])


def sweep(d,fg):
    t,y,x,w,b,r,k=d
    rows=[]
    peaks=[]
    grid=np.arange(2,50.0001,.025)
    for label,p in [("primary",k+6),("screen",k+8),("coupled",len(b))]:
        a=x[:,:p]
        y0=y-a@solve(a,y,w)
        rss=w@y0**2
        u=np.linalg.qr(a*np.sqrt(w[:,None]),mode="reduced")[0]
        def gain(g):
            z=pair(t,g)*np.sqrt(w[:,None])
            z-=u@(u.T@z)
            if np.linalg.cond(z)>1.e5:
                return 0.
            q=z.T@(y0*np.sqrt(w))
            return q@np.linalg.solve(z.T@z,q)/rss
        power=np.array([gain(g) for g in grid])
        window=np.abs(np.exp(2j*np.pi*np.outer(grid,t))@w)**2/w.sum()**2
        for g,h,v in zip(grid,power,window):
            rows.append(dict(stage=label,frequency=g,partial=h,window=v))
        best=grid[np.argmax(power)]
        peaks.append(dict(stage=label,grid_best=best,grid_gain=power.max(),
                          **{f"relative_gain{k:+d}":gain(fg[1]+k*SID) for k in range(-2,3)}))
    return pd.DataFrame(rows),pd.DataFrame(peaks)


def run(which):
    rows=[]
    surveys=["OGLE-IV","OGLE-II"] if which=="ground" else [which]
    for name in surveys:
        for tag in ("sines","screen","harmonics","coupled"):
            choices=["formal","equal"]
            if which!="ground":
                choices+=["jitter"]
            if name=="late":
                choices+=["cycle"]
            for mode in choices:
                z,d=model(name,tag,mode)
                rows.extend(z)
                if tag=="coupled" and mode=="formal" and which!="ground":
                    grid,peaks=sweep(d,extract(name)[-1])
                    grid.to_csv(C/("periodogram-"+name+".csv"),index=False)
                    save(peaks,"residual_peaks_"+name)
                    print(peaks.round(5).to_string(index=False))
    q=pd.DataFrame(rows)
    save(q,"shape_"+which)
    print(q[(q.model=="coupled")&q.component.isin(["g","sum","difference"])][
         ["data","weight","rms","component","amplitude","error","score"]].round(5).to_string(index=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("run",choices=["ground","early","late"])
    run(parser.parse_args().run)
