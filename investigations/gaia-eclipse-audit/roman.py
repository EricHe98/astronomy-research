"""Fixed Roman completeness, variability, neighbourhood and matching tests."""
import argparse
import warnings
from catalogues import np,pd,read,save
from register import REASONS,calibrated,path,med
from footprints import VISITS


def setup():
    g=read("targets").query("test_box").copy()
    g=g.merge(read("target_models")[["source_id","frequency","frequency_error"]],
              on="source_id",validate="one_to_one")
    g["name"]="DR3_"+g.source_id
    g["type"]="Gaia"
    g["scale"]=g.width
    g["basis"]="G_width"
    o=read("ogle_widths").rename(columns={"ogle":"name"}).copy()
    o["type"]="OGLE"
    o["frequency"]=1/o.P
    o["frequency_error"]=0.
    o["scale"]=o.name.map(g[g.known].set_index("binary_name").width)
    o["basis"]=np.where(o.scale.isna(),"I_depth","G_width")
    o["scale"]=o.scale.fillna(o.depth1)
    assert o.basis.eq("G_width").sum()==3
    keys="name type frequency frequency_error scale basis".split()
    q=pd.concat([g[keys],o[keys]],ignore_index=True)
    p=read("positions").merge(q,on="name",validate="one_to_one")
    assert len(p)==289 and p.scale.gt(0).all()
    return p


def gaps(t,f,err):
    if len(t)<2:
        return [1.]*3
    p=np.sort(((t-t[0])[None,:]*(f+err*np.array([-2.,0.,2.]))[:,None])%1,axis=1)
    return np.diff(p,axis=1,append=p[:,:1]+1).max(axis=1)


def widths(y):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        w=np.ptp(np.nanquantile(y,[.1,.9],axis=0),axis=0)
    return np.where(np.sum(np.isfinite(y),axis=0)>=2,w,np.nan)


def choices(z):
    inner=(z["role"]=="near") & (z["sep"]<=.5)
    clean=inner & (z["reference_code"]==0)
    nearest=np.flatnonzero(inner & (z["sep"]<=.3))
    nearest=nearest[0] if len(nearest) else -1
    bright=np.flatnonzero(clean)
    bright=bright[np.argmax(z["reference"][bright])] if len(bright) else -1
    return dict(nearest=nearest,brightest=bright)


def light(z):
    raw,code,n=calibrated(z,slice(None))
    assert np.array_equal(np.isfinite(raw),code==0)
    # A constant offset in magnitude has no effect on width.
    return -2.5*np.log10(raw),code,n


def measure(a,v,z):
    n=VISITS[v][1]
    bjd=z["bjd"]
    assert len(bjd)==n and np.all(np.diff(bjd)>0)
    y,code,ties=light(z)
    counts=np.isfinite(y).sum(axis=0)
    full=widths(y)
    chunks=[full]
    if v=="late":
        for part in range(3):
            chunks.append(widths(y[np.arange(n)//216!=part]))
    envelope=np.maximum.reduce(chunks)
    ref=z["reference"]
    sep=z["sep"]
    ix=np.arange(len(ref))
    close=(sep<=.5)&(ref>0)&np.isfinite(ref)
    rows=[]
    near=[]
    picks=choices(z)
    for i in ix[z["role"]=="near"]:
        near.append(dict(name=a.name,visit=v,refkey=str(z["refkey"]),row=z["row"][i],
                         nearest=picks["nearest"]==i,brightest=picks["brightest"]==i,
                         sep=sep[i],ra=z["ra"][i],dec=z["dec"][i],flux=ref[i],
                         ref_code=z["reference_code"][i],used=counts[i],observed=full[i],
                         envelope=envelope[i]))
    for rule,i in picks.items():
        common=dict(name=a.name,visit=v,rule=rule,type=a.type,basis=a.basis,scale=a.scale,
                    threshold=a.scale/2,refkey=str(z["refkey"]),available=True,
                    n05=(sep<=.5).sum(),n03=(sep<=.3).sum(),matched=i>=0)
        if i<0:
            rows.append(common)
            continue
        rivals=close & (ix!=i)
        clean=z["reference_code"][i]==0
        ratio=ref[rivals].max()/ref[i] if clean and rivals.any() else (0. if clean else np.nan)
        use=np.isfinite(y[:,i])
        gap=gaps(bjd[use],a.frequency,a.frequency_error)
        ctr=ix[z["role"]=="control"]
        if clean:
            d=abs(np.log(ref[ctr]/ref[i]))
            order=np.argsort(d,kind="stable")
            ctr=ctr[order[d[order]<=np.log(2)][:100]]
        else:
            ctr=ctr[:0]
        good=ctr[counts[ctr]>=.8*n]
        level=np.quantile(full[good],.9) if len(good) else np.nan
        stress=np.quantile(envelope[good],.9) if len(good) else np.nan
        detail=dict(row=z["row"][i],sep=sep[i],reference=ref[i],ref_code=z["reference_code"][i],
                    clean=clean,n_rival=rivals.sum(),rival_ratio=ratio,unambiguous=ratio<=.5,
                    isolated=clean and not rivals.any(),used=counts[i],fraction=counts[i]/n,
                    completeness=counts[i]>=.8*n,control_candidates=len(ctr),controls=len(good),
                    enough_controls=len(good)>=20,control90=level,control90_stress=stress,
                    low_scatter=level<a.scale/2.,gap_low=gap[0],gap_central=gap[1],gap_high=gap[2],
                    covered=(v=="early") or max(gap)<=.08,
                    measured=full[i],upper=envelope[i]+.01,
                    listed=int(np.sum(use & z["listed"])),median_ties=med(ties[use]),
                    median_mag_error=med((2.5/np.log(10))*z["err"][use,i]/z["flux"][use,i]))
        detail.update({"omit"+str(j):w[i] for j,w in enumerate(chunks[1:],1)})
        if v=="late":
            detail["listed_width"]=widths(y[z["listed"],i])
        detail.update({"n_"+key:int((code[:,i]==j).sum()) for j,key in enumerate(REASONS)})
        rows.append({**common,**detail})
    return rows,near


GATES=["available","matched","clean","unambiguous","completeness","enough_controls","low_scatter","covered"]


def finish(rows):
    x=pd.DataFrame(rows)
    for k in GATES+["isolated"]:
        x[k]=x[k].eq(True)
    x["measurable"]=x[GATES].all(axis=1)
    x["losses"]=["|".join(k for k,ok in zip(GATES,vals) if not ok) or "none"
                 for vals in x[GATES].values]
    x.loc[~x.available,"losses"]="no exposure"
    x.loc[x.available & ~x.matched,"losses"]="no reference"
    x["quiet"]=x.visit.eq("late") & x.measurable & x.upper.lt(x.threshold)
    x["large_early"]=x.visit.eq("early") & x.measured.gt(x.threshold)
    x["contradiction"]=x.measurable & x.large_early
    return x


def run(ready=False):
    q=setup()
    rows=[]
    near=[]
    for a in q.itertuples():
        for v in VISITS:
            if not getattr(a,v+"_visible"):
                for rule in ["nearest","brightest"]:
                    rows.append(dict(name=a.name,visit=v,rule=rule,type=a.type,basis=a.basis,scale=a.scale,
                                     threshold=a.scale/2,available=False,matched=False))
                continue
            f=path(v,a.name)
            if ready and not f.exists():
                continue
            with np.load(f) as h:
                r,u=measure(a,v,dict(h))
            rows.extend(r)
            near.extend(u)
    result=finish(rows)
    if not ready:
        assert len(result)==4*len(q) and not result.duplicated(["name","visit","rule"]).any()
        save(result,"roman")
        save(pd.DataFrame(near),"neighbours")
    print(result.query("rule=='nearest'").groupby(["type","visit"])[
        ["available","matched","clean","unambiguous","completeness","enough_controls",
         "low_scatter","covered","measurable","quiet","contradiction"]].sum().to_string())


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--ready",action="store_true")
    run(p.parse_args().ready)
