"""Post-test IBE footprint check and adversarial completion of missing W1 minima."""
import numpy as np
import pandas as pd
from basics import read,C,sample,save,bjd,centered
from paired import series
from optical import arrays
from fitting import fit


def one(a):
    d=pd.read_csv(C/f"ibe-{a.KIC}.csv",dtype={"scan_id":str})
    d=d[(d.band==1)&(d.qual_frame==10)].copy()
    d["obs"]=d.scan_id+"_"+d.frame_num.astype(str)
    z=series(a.KIC,"w1")
    cat=pd.read_csv(C/f"{a.KIC}-neo-w1.csv",dtype={"obs":str})
    # Minimum distance to a footprint side in a tangent approximation. Only for diagnostics.
    poly=d[["ra1","dec1","ra2","dec2","ra3","dec3","ra4","dec4"]].to_numpy().reshape(-1,4,2)
    poly=(poly-[a.RA_ICRS,a.DE_ICRS])*3600*[np.cos(np.deg2rad(a.DE_ICRS)),1.]
    v=np.roll(poly,-1,axis=1)-poly
    d["edge"]=(abs(poly[:,:,0]*v[:,:,1]-poly[:,:,1]*v[:,:,0])/np.hypot(v[:,:,0],v[:,:,1])).min(axis=1)
    missing=d[~d.obs.isin(cat.obs)]
    r=dict(KIC=a.KIC,group=a.group,frames=len(d),absent=len(missing),edge30=sum(missing.edge<30),
           interior=sum(d.edge>=30),interior_absent=sum(missing.edge>=30),covered=len(z))
    d=d[~d.obs.isin(z.obs)].copy()
    d["t"]=bjd(d.mjd_obs+3.85/86400,a.RA_ICRS,a.DE_ICRS)
    d["px"]=((d.t-a.anchor)/a.p)%1
    d=d[abs(centered(d.px))<=.05].copy()
    r["fail_primary"]=len(d)
    if len(d):
        nearest=abs(d.t.to_numpy()[:,None]-z.t.to_numpy()[None,:]).argmin(axis=1)
        # A visit with no surviving reference is unconstrained by this estimator.
        d["sep"]=abs(d.t.to_numpy()-z.t.to_numpy()[nearest])
        d["season"]=z.season.to_numpy()[nearest]
        d["blk"]=d.season
        j=abs(centered(d.px.to_numpy()[:,None]-z.px.to_numpy()[None,:])).argmin(axis=1)
        d["f"]=z.f.to_numpy()[j]
        d["err"]=z.err.to_numpy()[j]
        d=d[d.sep<30].copy()
    r["filled"]=len(d)
    for label,k in (("two_sigma",2),("zero",None)):
        if len(d):
            temp=d.copy()
            temp["f"]=0. if k is None else np.maximum(0,temp.f-k*temp.err)
            x=pd.concat([z,temp],ignore_index=True)
        else:
            x=z
        r[label]=a.r_A-fit(*arrays(x)[:4])[0]["A"]
        r[label+"_plain"]=a.r_A-fit(*arrays(x)[:4],robust=0)[0]["A"]
    return r


def main():
    a=read("pairs").query("included")
    s=sample().merge(read("clocks")[["KIC","anchor","p"]],on="KIC").merge(a[["KIC","r_A"]],on="KIC")
    d=pd.DataFrame([one(row) for row in s.itertuples()])
    save(d,"completeness")
    print(d.groupby("group")[["frames","absent","edge30","interior","interior_absent","fail_primary","filled"]].sum().to_string())
    print(d.groupby("group")[["two_sigma","zero","two_sigma_plain","zero_plain"]].median().round(4).to_string())


if __name__=="__main__":
    main()
