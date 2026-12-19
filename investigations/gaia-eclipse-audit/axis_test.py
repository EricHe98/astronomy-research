"""Test Roman-specified axes against scan-by-scan G, independently of DR4 labels."""
from scipy.stats import rankdata
from astrometry import data
from optical import load_epochs,CUT,curve
from catalogues import pd,np,read,save

HALFYEARS=range(6)
GROUPS=["extension","primary","known","positive","associated"]


def corr(x,y):
    # Last axis holds the visits. Allow an array of candidate orientations.
    a=rankdata(x,axis=-1)
    b=rankdata(y)
    a=a-a.mean(axis=-1,keepdims=True)
    b=b-b.mean()
    with np.errstate(invalid="ignore",divide="ignore"):
        return (a@b)/np.sqrt((a*a).sum(axis=-1)*(b@b))


def projected(theta,psi):
    return np.abs(np.cos(np.deg2rad(psi-np.asarray(theta)[...,None])))


def differences(y,p):
    order=np.argsort(p,kind="stable")
    n=len(y)//4
    return np.median(y[order[-n:]])-np.median(y[order[:n]])


def observations():
    t=load_epochs()
    s=data()
    # Keep photometric losses even when no astrometric record exists.
    x=t.merge(s,on=["dr4","transit_id"],how="left",validate="one_to_one")
    assert len(t)==len(x) and x[x.new].g_obs_time.max()-CUT<180*len(HALFYEARS)
    return x


def metric(a,d,which):
    earlier=which=="earlier"
    mask=d.strict if which=="strict" else d.main
    base=d[mask & (d.old if earlier else d.new)]
    z=base[np.isfinite(base.psi)]
    t=z.g_obs_time.to_numpy()
    psi=z.psi.to_numpy()
    y=z.g_mag.to_numpy()
    n=len(t)
    blocks=len(np.unique(np.floor((t-CUT)/90)))
    common=dict(source_id=a.source_id,series=which,n=len(base),angles=n,blocks=blocks)
    out=dict(q25=np.nan,q75=np.nan,r=np.nan,delta=np.nan,rotated=np.nan,
             minus=np.nan,plus=np.nan,orbit=np.nan)
    if n>=4 and np.isfinite(a.theta):
        p=projected(a.theta,psi)
        m=curve(a,((t-a.reference_time)*a.frequency)%1)
        lo,hi=np.quantile(p,[.25,.75])
        out.update(q25=lo,q75=hi,r=corr(p,y),delta=differences(y,p),
                   rotated=corr(projected(a.theta+45,psi),y),
                   minus=corr(projected(a.theta-10,psi),y),
                   plus=corr(projected(a.theta+10,psi),y),orbit=corr(m,y))
        # Reversing Gaia's motion along the same axis should preserve the sign.
        for label,sel in [("forward",psi<180),("reverse",psi>=180)]:
            out[label]=corr(p[sel],y[sel]) if sel.sum()>=8 else np.nan
        for k in HALFYEARS:
            keep=np.floor((t-CUT)/180)!=k
            if not earlier:
                out[f"omit{k}"]=corr(p[keep],y[keep]) if keep.sum()>=12 else np.nan
    tests=dict(position=a.located,companion_found=a.n_companions>0,repeat=a.confirmed,
               coverage=n>=20,matched=n>=.8*len(base) and len(base)>0,seasons=blocks>=4,
               projection=(out["q25"]<=.5 and out["q75"]>=.75),finite=np.isfinite(out["r"]))
    return {**common,**out,**tests,"eligible":all(tests.values()),
            "losses":"|".join(k for k,b in tests.items() if not b) or "none"},(psi,y)


def med_boot(det,values,draws=10000,seed=1018):
    v=np.asarray(values)
    if not len(v):
        return np.nan,np.nan
    ix=np.argsort(v)
    d=np.asarray(det)[ix]
    assert np.all((d>0)&(d<=18)) and np.isfinite(v).all()
    rng=np.random.default_rng(seed)
    resampled=rng.integers(1,19,size=(draws,18))
    weights=np.column_stack([(resampled==k).sum(axis=1) for k in range(1,19)])
    count=np.cumsum(weights[:,d-1],axis=1)
    count=count[count[:,-1]>0]
    a=(count<=((count[:,-1]-1)//2)[:,None]).sum(axis=1)
    b=(count<=(count[:,-1]//2)[:,None]).sum(axis=1)
    return np.quantile((v[ix][a]+v[ix][b])/2,[.025,.975])


def shuffle(z,points,draws=9999,seed=1018):
    if not len(z):
        return 0,np.nan,np.nan,np.nan
    z=z.reset_index(drop=True)
    trials=np.zeros((len(z),draws))
    rng=np.random.default_rng(seed)
    fixed=0
    for _,g in z.groupby("late_det"):
        # Assign the measured axes, preserving the actual set in every detector.
        order=np.argsort(rng.random((draws,len(g))),axis=1)
        fixed+=int(len(g)==1)
        for k,i in enumerate(g.index):
            psi,y=points[z.source_id[i]]
            rs=corr(projected(g.theta.to_numpy(),psi),y)
            np.testing.assert_allclose(rs[k],z.r[i],atol=1e-10)
            trials[i]=rs[order[:,k]]
    sims=np.median(trials,axis=0)
    excess=(sims>=z.r.median()-1.e-12).sum()
    return fixed,np.median(sims),int(excess),(1+excess)/(1+draws)


def evaluate(x,points):
    out=[]
    for label in GROUPS:
        g=x[x[label]]
        z=g[g.eligible].sort_values("source_id")
        fixed,null,excess,p=shuffle(z,points)
        for subset,h in [("all",z),("single",z[z.n_companions==1]),
                         ("inside",z[z.rho<=.3]),("outside",z[z.rho>.3])]:
            row=dict(group=label,subset=subset,roster=len(g),located=g.located.sum(),
                     repeated=g.confirmed.sum(),n=len(h),detectors=h.late_det.nunique())
            for key in ["r","delta","rotated","minus","plus","orbit","forward","reverse",
                        *[f"omit{k}" for k in HALFYEARS]]:
                a=h[np.isfinite(h[key])]
                row[key]=a[key].median()
                row["n_"+key]=len(a)
                if key in ["r","delta","orbit","rotated"]:
                    row[key+"_lo"],row[key+"_hi"]=med_boot(a.late_det,a[key])
            if subset=="all":
                row.update(singletons=fixed,shuffle_median=null,exceed=excess,p=p)
                if label in ["extension","primary"]:
                    row["passes"]=bool(len(h)>=(20 if label=="extension" else 8)
                        and row["detectors"]>=6 and row["r"]>.25 and row["delta"]>.02
                        and row["r_lo"]>0 and all(row[f"omit{k}"]>0 for k in HALFYEARS)
                        and (label!="extension" or p<.01))
            out.append(row)
    return pd.DataFrame(out)


def main():
    t=observations()
    q=read("targets").merge(read("links")[["source_id","dr4"]],on="source_id",validate="one_to_one")
    axes=read("sky_axes").rename(columns={"count":"n_companions","ra":"wfi_ra","dec":"wfi_dec"})
    q=q.merge(axes,on="source_id",validate="one_to_one")
    q["extension"]=q.unmatched & ~q.primary
    q["associated"]=q.test_box & ~q.unmatched
    a=q.merge(read("target_models"),on="source_id",validate="one_to_one",suffixes=("_old",""))
    groups=dict(list(t.groupby("dr4")))
    rows=[]
    points={}
    for s in a.itertuples():
        d=groups.get(s.dr4,t.iloc[:0])
        for name in ["new","strict","earlier"]:
            row,obs=metric(s,d,name)
            rows.append(row)
            if name=="new":
                points[s.source_id]=obs
    f=pd.DataFrame(rows)
    save(f,"axis_checks")
    x=q.merge(f[f.series=="new"],on="source_id",validate="one_to_one")
    save(x,"axis_results")
    z=evaluate(x,points)
    save(z,"axis_summary")
    print(z[z.subset=="all"][["group","roster","repeated","n","detectors","r","r_lo","r_hi",
          "delta","rotated","orbit","singletons","p","passes"]].round(4).to_string(index=False))


if __name__=="__main__":
    main()
