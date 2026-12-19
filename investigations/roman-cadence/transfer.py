"""Forecast a distinct visit. Neither the phase nor the amplitude is refit on the test date."""
from scan import population,output,frequencies
from align import *
from clockfit import pair,solve,mad,SID
from images import LEAD,label_for


def measurements(s,block):
    file=output(block,getattr(s,block+"_det"))
    z=pd.read_csv(file)
    return z[(z.id==s.id)&(z.role=="target")].iloc[0]


def curve(k,block,clock=LEAD):
    with np.load(path(k,block)) as z:
        j=np.flatnonzero(z["role"]=="target").item()
        y,e=z["mag"][:,j],z["err"][:,j]
        t=read("images_"+label_for(block,clock)).hjd.to_numpy()-2461374.5
        good=np.isfinite(y+e)
        return t[good],np.expm1(-.4*np.log(10)*y[good]),e[good],np.flatnonzero(good)


def basis(t,f,g,mode):
    freqs=[f,2*f,3*f]
    if mode!="primary":
        freqs.append(g)
    if mode in ("harmonics","coupled"):
        freqs.extend([2*g,3*g])
    if mode=="coupled":
        freqs.extend([f+g,abs(g-f)])
    return np.column_stack([np.ones(len(t)),(t-t.mean())/np.ptp(t)]+[pair(t,h) for h in freqs])


def fit(x,y,e):
    w0=np.clip(np.median(e)/e,.5,2)**2
    w=w0
    for _ in range(4):
        b=solve(x,y,w)
        r=y-x@b
        lim=3*max(mad(r),np.median(e)*np.log(10)*.4)
        w=w0*lim/np.maximum(abs(r),lim)
    return b[2:]


def forecast(train,test,f,g,skip=None,omit=None,modes=("primary","screen","coupled")):
    tt,yt,et,idx=train
    t,y,e,seq=test
    p=idx//108!=skip if skip is not None else np.ones(len(tt),bool)
    use=~omit if omit is not None else np.ones(len(t),bool)
    ans={}
    for mode in modes:
        for k in ([0] if mode=="primary" else [0,-2,-1,1,2]):
            tag=mode+(f"{k:+d}" if k else "")
            a=basis(tt[p],f,g+k*SID,mode)
            b=fit(a,yt[p],et[p])
            z=basis(t[use],f,g+k*SID,mode)
            model=z[:,2:]@b
            residual=y[use]-model
            trend=z[:,:2]@np.linalg.lstsq(z[:,:2],residual,rcond=1.e-9)[0]
            ans[tag]=(np.mean((residual-trend)**2),model+trend)
    return ans


def one(s):
    row=dict(id=s.id,kind=s.kind,I_pass=s.passes,late=s.late,early=s.early,eligible=False)
    if not s.late or not s.early:
        return dict(row,status="one_visit"),None
    f,g=frequencies(s)
    if not np.isfinite(f+g):
        return dict(row,status="no_frequency"),None
    a,b=measurements(s,"early"),measurements(s,"late")
    row.update(short_n=a.n,long_n=b.n)
    if a.status!="fit" or b.status!="fit":
        return dict(row,status="missing_fit"),None
    row["separation"]=np.linalg.norm(unit(a.ra,a.dec)-unit(b.ra,b.dec))*ARC
    if row["separation"]>.10:
        return dict(row,status="identity"),None
    if b.n<400 or b.hours<16 or a.n<100 or a.hours<3:
        return dict(row,status="coverage"),None
    if not np.isfinite(b.primary_score) or b.primary_score<4:
        return dict(row,status="weak_primary"),None
    train=curve(s.id,"late")
    test=curve(s.id,"early")
    t,y,e,seq=test
    whole=forecast(train,test,f,g)
    row.update(status="measured",eligible=True)
    for k,(mse,_) in whole.items():
        row["rms_"+k]=np.sqrt(mse)
    # Only coefficients separating the three principal hypotheses are resampled.
    def change(d):
        return np.array([d["primary"][0]-d[key][0] for key in ("screen","coupled")])
    sets={"training":[forecast(train,test,f,g,skip=k) for k in np.unique(train[-1]//108)]}
    for group,h in [("half",.5),("two",2)]:
        bins=np.floor((t-t.min())*24/h)
        sets[group]=[forecast(train,test,f,g,omit=bins==k) for k in np.unique(bins)]
    delta=change(whole)
    for j,label in enumerate(["screen","coupled"]):
        errors=[]
        for tag,parts in sets.items():
            v=np.array([change(d)[j] for d in parts])
            err=np.std(v)*np.sqrt(len(v)-1) if len(v)>=3 else np.nan
            errors.append(err)
            row[label+"_"+tag]=err
            row[label+"_worst_"+tag]=v.min()
        row[label+"_improvement"]=delta[j]
        row[label+"_err"]=np.nanmax(errors)
        row[label+"_best_rival"]=min(row[f"rms_{label}{k:+d}"] for k in [-2,-1,1,2])
    detail=pd.DataFrame(dict(step=seq,t_h=24*(t-t.min()),relative=y,**{k:v[1] for k,v in whole.items()}))
    return row,detail


def run(quick):
    q=population()
    if quick:
        q=q[q.id==LEAD]
    out=[]
    for s in q.itertuples():
        z,d=one(s)
        out.append(z)
        if s.id==LEAD and d is not None:
            d.to_csv(C/"prediction.csv",index=False)
    p=pd.DataFrame(out)
    print(p[p.id==LEAD].T.to_string(header=False))
    if not quick:
        assert len(p)==276
        save(p,"transfers")
        print(pd.crosstab(p.kind,p.status))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--lead",action="store_true")
    run(p.parse_args().lead)
