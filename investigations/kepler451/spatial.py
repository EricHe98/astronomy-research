"""Same photons, different failure modes. Track spatial growth and common position errors."""
import json
import numpy as np
import pandas as pd
from scipy.stats import ncx2
from astropy.table import Table
from preflight import HERE,STAR,save
from wise_test import DIR,records,stars
from budget import ZERO,projected


def selected(source,b):
    z=records(source,"neo",b)
    a=Table.read(DIR/(source+"-ap.txt"),format="ascii.ipac").to_pandas()
    a["obs"]=a.scan_id.astype(str)+"_"+a.frame_num.astype(str)
    # No duplicates at selected positions. Reject any ambiguous lookup.
    a=a[~a.obs.duplicated(keep=False)].set_index("obs")
    z=z[z.usable&z.outside].copy()
    z["x"]=-.5*np.cos(2*np.pi*z.phase)
    z["profile"]=z.flux*ZERO[b][0]*1000*10**(-.4*13)
    for i in [1,2,3]:
        p=b+"mag_"+str(i)
        q=b+"sigm_"+str(i)
        f=b+"flg_"+str(i)
        for key in [p,q,f]:
            a[key]=pd.to_numeric(a[key],errors="coerce")
        mag,err,flag=a.reindex(z.obs.to_numpy())[[p,q,f]].to_numpy(dtype=float,na_value=np.nan).T
        z["ap"+str(i)]=np.where(err>0,1000*ZERO[b][0]*10**(-.4*mag),np.nan)
        z["q"+str(i)]=flag
    return z


def growth(z,flag,filt,apertures=(1,2,3)):
    common=z.copy()
    for i in apertures:
        common=common[(common["q"+str(i)]<=flag)&common["ap"+str(i)].notna()]
    d=common[common.groupby("season").obs.transform("size")>=2]
    result=dict(variant=filt,n_before=len(z),n_common=len(common),n=len(d),epochs=d.season.nunique())
    if len(d)==0:
        return result
    cols=["profile"]+["ap"+str(i) for i in apertures]
    centered=d[["x",*cols]]-d.groupby("season")[["x",*cols]].transform("mean")
    moments=(centered.mul(centered.x,axis=0)).groupby(d.season).sum().to_numpy()
    if moments[:,0].sum()<=1e-7:
        return result
    for col,val in zip(cols,moments.sum(0)[1:]/moments.sum(0)[0]):
        result["delta_"+col]=val
        result["mean_"+col]=d[col].mean()
    if "ap3" in cols:
        result["steady_ratio"]=np.median(d.ap1/d.ap3)
        result["delta_ratio"]=result["delta_ap1"]/result["delta_ap3"]
        # Planned growth comparison, followed by a post-hoc radial-PSF diagnostic.
        contrast=d.ap1-.5*d.ap3
        net=contrast-contrast.groupby(d.season).transform("mean")
        result["margin"]=result["delta_ap1"]-.5*result["delta_ap3"]
        result["margin_norm"]=result["margin"]/result["mean_profile"]
        extra=d[["east","north","chi"]]-d.groupby("season")[["east","north","chi"]].transform("mean")
        dm=np.column_stack([centered.x,extra])
        good=np.isfinite(dm).all(axis=1)
        if good.sum()>5 and np.linalg.matrix_rank(dm[good])==4:
            result["adjusted_margin"]=np.linalg.lstsq(dm[good],net.to_numpy()[good],rcond=None)[0][0]
    n=len(moments)
    if n<4:
        return result
    counts=np.random.default_rng(7914).multinomial(n,np.ones(n)/n,size=6000)
    draws=counts@moments
    slopes=draws[:,1:]/draws[:,0,None]
    for col,sample in zip(cols,slopes.T):
        result[col+"_lo"],result[col+"_hi"]=np.quantile(sample,[.025,.975])
    if "ap3" in cols:
        finite=abs(slopes[:,-1])>1.e-12
        if finite.any():
            result["ratio_lo"],result["ratio_hi"]=np.quantile(slopes[finite,1]/slopes[finite,-1],[.025,.975])
        result["zero_large"]=int((~finite).sum())
        margin=slopes[:,1]-.5*slopes[:,-1]
        result["margin_lo"],result["margin_hi"]=np.quantile(margin,[.025,.975])
        result["nonpositive_large"]=int((slopes[:,-1]<=0).sum())
    return result


def astrometry(stars_data):
    # Match comparison residuals by scan+frame, with no target in the reference.
    # Centring by star and season removes each object's own long term offset.
    records=[]
    for key,a in stars_data.items():
        if len(a)==0:
            continue
        a=a.copy()
        a[["east","north"]]-=a.groupby("season")[["east","north"]].transform("median")
        records.append(a[["source","obs","east","north"]])
    raw=pd.concat(records)
    rows=[]
    for key,a in stars_data.items():
        d=a.copy()
        if d.empty:
            rows.append(dict(source=key,n=0))
            continue
        others=raw[(raw.source!=STAR)&(raw.source!=key)].groupby("obs")
        ref=others[["east","north"]].median()
        d=d[d.obs.map(others.size())>=8].copy()
        d=d[d.groupby("season").obs.transform("size")>=2].copy()
        if len(d)==0:
            rows.append(dict(source=key,n=0))
            continue
        d["dx"]=d.x-d.groupby("season").x.transform("mean")
        d["y"]=d.flux/d.groupby("season").flux.transform("mean")-1
        r=dict(source=key,n=len(d))
        for tag in ["raw","relative"]:
            if tag=="relative":
                for axis in ["east","north"]:
                    d[axis]-=d.obs.map(ref[axis])
            v=projected(d)
            for axis in ["along","across"]:
                r[tag+"_"+axis],r[tag+"_"+axis+"_lo"],r[tag+"_"+axis+"_hi"]=v[axis]
        rows.append(r)
    return rows


def main():
    ctrl,_=stars("F213")
    results=[]
    peers=[]
    for b in ZERO:
        objects={key:selected(key,b) for key in [STAR,*ctrl.Source]}
        for key,z in objects.items():
            for label,limit,apers in [("clear",0,(1,2,3)),("allow_neighbour",1,(1,2,3)),
                 ("allow_bad",3,(1,2,3)),("small_clear",0,(1,)),("small_no_bad",1,(1,))]:
                results.append(dict(source=key,band=b,**growth(z,limit,label,apers)))
            if key==STAR:
                for scan in (1,-1):
                    results.append(dict(source=key,band=b,**growth(z[z.scan==scan],3,"scan"+str(scan))))
                save(z[["obs","season","phase","scan","profile","ap1","ap2","ap3","q1","q2","q3"]],b+"_apertures")
        peers.extend([dict(band=b,**r) for r in astrometry(objects)])
    t=pd.DataFrame(results)
    save(t,"growth")
    save(pd.DataFrame(peers),"centroids")
    sample=[]
    for width in np.arange(5,8.01,.5):
        sigma=width/np.sqrt(8*np.log(2))
        for offset in [0,7.]:
            v=ncx2.cdf((np.array([5.5,8.25,11.])/sigma)**2,2,(offset/sigma)**2)
            sample.append(dict(fwhm=width,offset=offset,small=v[0],middle=v[1],large=v[2],ratio=v[0]/v[2]))
    save(pd.DataFrame(sample),"aperture_models")
    print(t[t.source==STAR][["band","variant","n","epochs","delta_profile","delta_ap1","delta_ap2",
            "delta_ap3","delta_ratio","ratio_lo","ratio_hi"]].round(3).to_string(index=False))
    print(pd.DataFrame(peers).query("source==@STAR").round(4).to_string(index=False))


if __name__=="__main__":
    main()
