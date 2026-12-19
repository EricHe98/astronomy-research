"""Post-screen challenges to the Roman orientation diagnostic."""
from itertools import permutations,product
import math
from axis_test import corr,projected,observations,differences,CUT
from paired_stress import medians
from catalogues import read,save,np,pd


def exact(z,d):
    # Preserve the observed axes within each detector. Also condition every
    # assignment on the geometric coverage that allowed the star to enter.
    blocks=[]
    possible=[]
    for _,g in z.groupby("late_det"):
        all_r=[]
        valid=[]
        for a in g.itertuples():
            t=d[a.dr4]
            p=projected(g.theta.to_numpy(),t.psi.to_numpy())
            all_r.append(corr(p,t.g_mag.to_numpy()))
            low,high=np.quantile(p,[.25,.75],axis=1)
            valid.append((low<=.50)&(high>=.75))
        assert len(g)<=7
        perm=np.array(list(permutations(range(len(g)))))
        blocks.append(np.asarray(all_r)[np.arange(len(g)),perm])
        possible.append(np.asarray(valid)[np.arange(len(g)),perm].all(axis=1))
    assert math.prod(len(k) for k in blocks)<=200000
    indices=np.asarray(list(product(*(range(len(k)) for k in blocks))))
    scores=np.concatenate([b[indices[:,j]] for j,b in enumerate(blocks)],axis=1)
    ok=np.logical_and.reduce([b[indices[:,j]] for j,b in enumerate(possible)])
    value=np.median(scores,axis=1)
    assert ok[0] and np.isclose(value[0],z.r.median())
    tail=value>=value[0]-1.e-12
    return dict(possible=len(ok),tail=tail.sum(),exact_p=tail.mean(),conditional=ok.sum(),
                conditional_tail=tail[ok].sum(),conditional_p=tail[ok].mean())


def wrank(x,w):
    left=(x[:,None]>x[None,:]).astype(float)
    tie=(x[:,None]==x[None,:]).astype(float)
    return w@(left+.5*tie-.5).T


def draw_statistics(p,y,w):
    a=wrank(p,w)
    b=wrank(y,w)
    with np.errstate(divide="ignore",invalid="ignore"):
        r=(a*b*w).sum(axis=1)/np.sqrt((a*a*w).sum(axis=1)*(b*b*w).sum(axis=1))
    ix=np.argsort(p,kind="stable")
    def extreme(order):
        wt=w[:,order]
        start=np.cumsum(wt,axis=1)-wt
        chosen=np.minimum(wt,np.maximum(0,w.sum(axis=1)[:,None]//4-start))
        return medians(np.broadcast_to(y[order],wt.shape),chosen)
    change=extreme(ix[::-1])-extreme(ix)
    return r,change


def crossed(z,d,days,n=5000):
    sky=z.late_det.to_numpy()
    b=np.unique(np.concatenate([np.floor((d[k].g_obs_time-CUT)/days) for k in z.dr4]))
    rng=np.random.default_rng(1018+days)
    time=rng.choice(b,(n,len(b)))
    weights=np.column_stack([(time==j).sum(axis=1) for j in b])
    det=rng.integers(1,19,size=(n,18))
    copies=np.column_stack([(det==j).sum(axis=1) for j in range(1,19)])
    scores=[]
    contrasts=[]
    for a in z.itertuples():
        x=d[a.dr4]
        y=x.g_mag.to_numpy()
        p=projected(a.theta,x.psi.to_numpy())
        block=np.searchsorted(b,np.floor((x.g_obs_time.to_numpy()-CUT)/days))
        w=weights[:,block]
        r,delta=draw_statistics(p,y,np.vstack([np.ones(len(y),int),w]))
        np.testing.assert_allclose([r[0],delta[0]],[a.r,a.delta],atol=1.e-9)
        enough=(w.sum(axis=1)>=12)&((weights[:,np.unique(block)]>0).sum(axis=1)>=2)
        scores.append(np.where(enough,r[1:],np.nan))
        contrasts.append(np.where(enough,delta[1:],np.nan))
    result=dict(days=days,draws=n,blocks=len(b))
    for name,values in [("r",scores),("delta",contrasts)]:
        m=medians(np.column_stack(values),copies[:,sky-1])
        result[name+"_valid"]=np.isfinite(m).sum()
        result[name+"_lo"],result[name+"_hi"]=np.nanquantile(m,[.025,.975])
    return result


def main():
    u=observations()
    x=read("axis_results").query("eligible").sort_values("source_id")
    d=dict(list(u[u.main & u.new & u.psi.notna()].groupby("dr4")))
    z=read("axis_checks")
    summary=[]
    intervals=[]
    for name in ["extension","primary","known"]:
        g=x[x[name]]
        row=dict(group=name,n=len(g),**exact(g,d))
        for era in ["new","strict","earlier"]:
            t=z[z.series.eq(era)&z.source_id.isin(g.source_id)]
            for k in ["r","delta","orbit"]:
                row[era+"_"+k]=t[k].median()
            row[era+"_n"]=t.r.notna().sum()
            row[era+"_eligible"]=t.eligible.sum()
        row["same_sign"]=g.r.gt(0).sum()
        row["beats_rotated"]=g.r.gt(g.rotated).sum()
        summary.append(row)
        for days in [45,90,180]:
            intervals.append(dict(group=name,**crossed(g,d,days)))
    q=pd.DataFrame(summary)
    t=pd.DataFrame(intervals)
    save(q,"axis_permutations")
    save(t,"axis_intervals")
    print(q.iloc[:,:8].round(5).to_string(index=False))
    print(t.round(4).to_string(index=False))


if __name__=="__main__":
    main()
