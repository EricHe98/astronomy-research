"""Challenge the same-transit comparison after inspecting its aggregate effect."""
from catalogues import read,save,np,pd
from paired import original,load_epochs,prediction,coefficient,CUT
from axis_test import med_boot

GROUPS=["unmatched","primary","extension","known","positive","associated"]
N=5000


def inputs():
    x=read("targets")
    x=x.merge(read("links")[["source_id","dr4","angular_distance","unreliable_g_photometry"]],
              on="source_id",validate="one_to_one")
    x=x.merge(read("paired").query("rule=='main'"),on="source_id",validate="one_to_one")
    x=x.merge(read("field")[["source_id","ipd_frac_multi_peak","bp_rp","ruwe"]],
              on="source_id",validate="one_to_one")
    x["extension"]=x.unmatched & ~x.primary
    x["associated"]=x.test_box & ~x.unmatched
    return x


def pairs(q):
    d=original()
    h=load_epochs()
    a=d[d.main].merge(q[["source_id","dr4"]],on="source_id",validate="many_to_one")
    z=a.merge(h[h.main & h.old],on=["dr4","transit_id"],validate="one_to_one")
    z=z[(z.g_transit_time-z.g_obs_time).abs()*86400<=60].copy()
    assert len(z)==q.shared.sum()
    assert not z.transit_id.duplicated().any()
    assert not d.transit_id.isin(h.loc[h.new,"transit_id"]).any()
    values=read("target_models")
    models={a.source_id:a for a in values.itertuples()}
    z["model"]=np.nan
    for k,g in z.groupby("source_id"):
        z.loc[g.index,"model"]=prediction(models[k],g.g_transit_time.to_numpy())
    z["change"]=z.g_mag-z.g_transit_mag
    return z


def check(g,a):
    m=g.model.to_numpy()
    dy=g.change.to_numpy()
    orig=g.g_transit_mag.to_numpy()
    new=g.g_mag.to_numpy()
    k=len(g)//4
    i=np.argsort(m,kind="stable")
    lo,hi=i[:k],i[-k:]
    # Use a direct difference series instead of subtracting fitted slopes.
    b=coefficient(m,dy)
    assert abs(b-a.coefficient_change)<1e-9
    # Separate fit using a two-column linear system, including the intercept.
    design=np.column_stack([np.ones(len(g)),m])
    fit=np.linalg.lstsq(design,np.column_stack([orig,new]),rcond=None)[0]
    np.testing.assert_allclose(fit[1],[a.coefficient3,a.coefficient4],atol=1e-8)
    def edge(y):
        return np.median(y[hi])-np.median(y[lo])
    # Common inverse-variance weights, comparing the SAME set of transits.
    v3=(2.5/np.log(10))*g.g_transit_flux_error/g.g_transit_flux
    w=1/(v3.to_numpy()**2+g.sigma.to_numpy()**2)
    weighted=np.linalg.lstsq(design*np.sqrt(w[:,None]),dy*np.sqrt(w),rcond=None)[0][1]
    # Phase is identical for both reductions. Timing differences should not matter.
    days=np.floor((g.g_transit_time.to_numpy()-CUT)/90)
    lod=np.array([coefficient(m[days!=j],dy[days!=j]) for j in np.unique(days)])
    return dict(source_id=a.source_id,edge_dr3=edge(orig),edge_dr4=edge(new),edge_residual=edge(dy),
                weighted=weighted,model_change_mag=b*a.width,median_offset=np.median(dy),
                omit_min=np.nanmin(lod),omit_max=np.nanmax(lod),all_negative=np.all(lod<0),
                ratio=a.coefficient4/a.coefficient3 if a.coefficient3>0 else np.nan)


def medians(values,weight):
    # Row-wise weighted median, including interpolation for even replicated counts.
    ix=np.argsort(values,axis=1)
    s=np.take_along_axis(values,ix,axis=1)
    count=np.cumsum(np.take_along_axis(weight,ix,axis=1)*np.isfinite(s),axis=1)
    total=count[:,-1]
    low=(count<=((total-1)//2)[:,None]).sum(axis=1)
    high=(count<=(total//2)[:,None]).sum(axis=1)
    out=np.full(len(values),np.nan)
    ok=total>0
    out[ok]=(s[ok,low[ok]]+s[ok,high[ok]])/2
    return out


def resample(g,p,days,n=N,group_names=GROUPS):
    # Resample the same time intervals for ALL sources, then whole sky detectors.
    # For a given object require at least two distinct sampled observing blocks
    # with leverage. The roster is frozen before the resampling.
    sel=p[p.source_id.isin(g.source_id)].copy()
    block=np.floor((sel.g_transit_time-CUT)/days).astype(int)
    ids,ix=np.unique(block,return_inverse=True)
    b=len(ids)
    rng=np.random.default_rng(1018+days)
    reps=rng.integers(0,b,(n,b))
    w=np.column_stack([(reps==j).sum(axis=1) for j in range(b)])
    d=rng.integers(1,19,(n,18))
    sky=np.column_stack([(d==j).sum(axis=1) for j in range(1,19)])
    keys=g.source_id.tolist()
    j=pd.Index(keys).get_indexer(sel.source_id)
    flat=j*b+ix
    def grid(y):
        return np.bincount(flat,weights=y,minlength=len(g)*b).reshape(len(g),b).T
    x=(sel.model-sel.groupby("source_id").model.transform("mean")).to_numpy()
    y=sel.change.to_numpy()
    freqs=grid(np.ones(len(sel)))
    def slopes(weights,values=y):
        count=weights@freqs
        ready=((weights>0).astype(int)@(freqs>0).astype(int))>=2
        with np.errstate(divide="ignore",invalid="ignore"):
            xm=weights@grid(x)
            top=weights@grid(x*values)-xm*(weights@grid(values))/count
            bottom=weights@grid(x*x)-xm*xm/count
            return np.where(ready & (bottom>1.e-12),top/bottom,np.nan)
    exact=slopes(np.ones((1,b)))[0]
    np.testing.assert_allclose(exact,g.coefficient_change.to_numpy(),atol=1e-9)
    v=slopes(w)
    baseline=slopes(w,sel.g_transit_mag.to_numpy())
    with np.errstate(divide="ignore",invalid="ignore"):
        ratio=1+v/baseline
    # Preserve the original roster for the ratio. Discard only undefined quotients.
    ratio[:,g.coefficient3.to_numpy()<=0]=np.nan
    leave=slopes(1-np.eye(b))
    out=[]
    omissions=[]
    for name in group_names:
        mask=g[name].to_numpy()
        det=g.late_det.to_numpy()[mask]
        sample=v[:,mask]
        time_only=np.nanmedian(sample,axis=1)
        both=medians(sample,sky[:,det-1])
        retained=medians(ratio[:,mask],sky[:,det-1])
        dr3=medians(baseline[:,mask],sky[:,det-1])
        dr4=medians(baseline[:,mask]+sample,sky[:,det-1])
        row=dict(group=name,days=days,blocks=b,n=int(mask.sum()),draws=n,
                 valid=int(np.isfinite(both).sum()),min_stars=int(np.isfinite(sample).sum(axis=1).min()))
        for label,t in [("time",time_only),("crossed",both),("ratio",retained),("dr3",dr3),("dr4",dr4)]:
            row[label+"_lo"],row[label+"_hi"]=np.nanquantile(t,[.025,.975])
        out.append(row)
        for k,code in enumerate(ids):
            v0=leave[k,mask]
            omissions.append(dict(group=name,days=days,drop_start=CUT+code*days,
                                  n=np.isfinite(v0).sum(),median=np.nanmedian(v0)))
    return out,omissions


def effects(q,group_names=GROUPS):
    rows=[]
    for name in group_names:
        g=q[q[name]]
        splits={"all":np.ones(len(g),bool),"same_id":g.dr4.eq(g.source_id),
                "changed_id":g.dr4.ne(g.source_id),"no_G_warning":g.unreliable_g_photometry.eq(False),
                "all_visits":g.fraction.eq(1.),"no_multi_peak":g.ipd_frac_multi_peak.eq(0),
                "multi_peak":g.ipd_frac_multi_peak.gt(0),"rank_le_045":g.global_ranking.le(.45),
                "rank_045_050":g.global_ranking.gt(.45)&g.global_ranking.le(.50),
                "rank_gt_050":g.global_ranking.gt(.50),
                "overlap":g.phot_g_mean_mag.between(18.,19.5)&g.width.between(.1,.3)}
        for lo,hi in [(0,18),(18,18.5),(18.5,19),(19,19.5),(19.5,30)]:
            splits[f"G_{lo}_{hi}"]=g.phot_g_mean_mag.gt(lo)&g.phot_g_mean_mag.le(hi)
        for label,mask in splits.items():
            z=g[mask]
            row=dict(group=name,subset=label,n=len(z),transits=z.shared.sum(),detectors=z.late_det.nunique(),
                     dropped=z.coefficient_change.lt(0).sum(),negative_loo=z.all_negative.sum(),
                     smaller_edge=z.edge_residual.lt(0).sum())
            for k in ["coefficient3","coefficient4","coefficient_change","coefficient_new",
                      "edge_residual","edge_dr3","edge_dr4","weighted","model_change_mag",
                      "delta_width","width3","width4","ratio"]:
                v=z[np.isfinite(z[k])]
                row[k]=v[k].median()
                if label=="all":
                    row[k+"_lo"],row[k+"_hi"]=med_boot(v.late_det,v[k])
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    q=inputs()
    p=pairs(q)
    g=q[q.well_sampled].reset_index(drop=True)
    groups=dict(list(p.groupby("source_id")))
    v=g.merge(pd.DataFrame([check(groups[a.source_id],a) for a in g.itertuples()]),
              on="source_id",validate="one_to_one")
    save(v,"processing")
    s=effects(v)
    save(s,"processing_groups")
    rows=[]
    dropped=[]
    for days in (45,90,180):
        records,jack=resample(v,p,days)
        rows.extend(records)
        dropped.extend(jack)
    t=pd.DataFrame(rows)
    save(t,"processing_intervals")
    save(pd.DataFrame(dropped),"processing_omissions")
    print(s[s.subset.eq("all")][["group","n","dropped","negative_loo","coefficient_change",
                                   "weighted","edge_residual","ratio"]].round(4).to_string(index=False))
    print(t[t.group.isin(["unmatched","primary","known"])].round(4).to_string(index=False))


if __name__=="__main__":
    main()
