"""TESS clock comparison. Fixed frequencies and a separate trend in each two days.

Map the in-phase signal before attempting to assign it to a star. A second
extraction of the same frames is a sensitivity check only.
"""
import argparse
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from cutouts import read,roster,location
from census import save,pd,CACHE
from periods import SID

OFFSET=np.r_[np.arange(-21,-1),np.arange(2,22)]*.05
Y,X=np.indices((11,11))
EDGE=np.maximum(abs(X-5),abs(Y-5))>=4
CACHEFIT=CACHE/"sector_fits"


def clocks(part):
    r=roster(part)
    if not len(r):
        return r
    if part in ("control","remaining"):
        c=read("control_checks").query("selected").copy()
        c["sign"]=np.where(c.groupby("paired").cumcount()%2==0,1.,-1.)
        q=c.merge(read("control_order")[["source_id","paired","period4","current"]],
                  on=["source_id","paired"],validate="one_to_one")
        q["first"]=2/q.period4
        q["second"]=q["first"]+q.sign*SID
        q["role"]="control"
    else:
        q=read("pilot" if part=="pilot" else "candidates")
        q["first"]=2/q.period4
        q["second"]=2/q.current
        q["role"]=np.where(q.ogle.eq("OGLE-SMC-ECL-08724"),"harmonic",part)
        q["paired"]=q.ogle
    v=r.merge(q[["source_id","paired","first","second","role"]],on="source_id",validate="many_to_one")
    assert len(v)==len(r) and v[["first","second"]].gt(0).all().all()
    return v


def linear(t):
    # Orthogonal projection avoids fitting hundreds of duplicate design matrices.
    group=np.floor((t-t.min())/2).astype(int)
    _,index=np.unique(group,return_inverse=True)
    u=np.eye(index.max()+1)[index]
    v=u/np.sqrt(u.sum(axis=0))
    h=t-t.min()
    dx=h-v @ (v.T @ h)
    p=u*dx[:,None]
    norm=np.linalg.norm(p,axis=0)
    return np.column_stack((v,p[:,norm>1.e-10]/norm[norm>1.e-10]))


def frequencies(f0,f1):
    exclude=np.array([f0,f1])[:,None]*np.array([.5,1,2])[None,:]
    tests=[]
    for f in [f0,f1]:
        other=f+OFFSET
        use=(other>=.5)&(np.min(abs(other[:,None]-exclude.ravel()),axis=1)>=.08-1.e-10)
        tests.append(other[use])
    return tests


def solve(t,y,freqs,sigma):
    trend=linear(t)
    data=y.reshape(len(t),-1)
    resid=data-trend @ (trend.T @ data)
    phase=(t-t.min())[:,None]*np.asarray(freqs)[None,:]*2*np.pi
    design=np.stack((np.cos(phase),np.sin(phase)),axis=-1).reshape(len(t),-1)
    design-=trend @ (trend.T @ design)
    z=design.reshape(len(t),-1,2).transpose(1,0,2)
    gram=np.einsum("fna,fnb->fab",z,z)
    inv=np.linalg.inv(gram)
    weights=inv @ z.transpose(0,2,1)
    # Return two coefficients for each frequency and light curve.
    coeff=(weights.reshape(-1,len(t)) @ resid).reshape(-1,2,resid.shape[1])
    r=resid[:,0]
    sse=r @ r-np.einsum("fa,fab,fb->f",coeff[:,:,0],gram,coeff[:,:,0])
    var=np.maximum(sse,0)/(len(t)-trend.shape[1]-2)
    err_emp=np.sqrt(var*np.linalg.eigvalsh(inv)[:,-1])
    quoted=(weights*sigma[None,None,:])
    err_flux=np.sqrt(np.linalg.eigvalsh(quoted @ quoted.transpose(0,2,1))[:,-1])
    return coeff,err_emp,err_flux,resid[:,0],trend.shape[1]


def cut(a):
    with fits.open(location(a),memmap=False) as h:
        d=h[1].data
        w=WCS(h[2].header,naxis=2)
        t=np.array(d["TIME"],float)
        quality=d["QUALITY"]
        y=np.array(d["FLUX"],float)
        s=np.array(d["FLUX_ERR"],float)
        x0,y0=w.all_world2pix([[a.ra,a.dec]],0)[0]
        xc,yc=np.rint([x0,y0]).astype(int)
        aperture=np.maximum(abs(X-xc),abs(Y-yc))<=1
        assert aperture.sum()==9 and not np.any(aperture&EDGE)
        b=(quality==0)
        c=b & np.isfinite(t) & np.isfinite(y[:,aperture]).all(axis=1)
        keep=c & (np.isfinite(y[:,EDGE]).sum(axis=1)>=EDGE.sum()/2)
        info=dict(raw=len(t),flags=int((~b).sum()),target=int((b&~c).sum()),sky=int((c&~keep).sum()),
                  kept=int(keep.sum()),days=np.ptp(t[keep]) if keep.any() else 0.,x0=x0,y0=y0,
                  xc=xc,yc=yc,seconds=h[1].header["TIMEDEL"]*86400,
                  start=np.nanmin(t),stop=np.nanmax(t))
        if info["kept"]<200 or info["days"]<10:
            return info,None
        stamp=y[keep]
        background=np.nanmedian(stamp[:,EDGE],axis=1)
        pixels=stamp-background[:,None,None]
        ap=pixels[:,aperture].sum(axis=1)
        center=pixels[:,yc,xc]
        sig=s[keep]
        var=np.where(np.isfinite(sig)&(sig>0),sig**2,0.)
        variance=var[:,aperture].sum(axis=1)+(np.pi/2)*81*np.median(var[:,EDGE],axis=1)/EDGE.sum()
        info["no_errors"]=(variance==0).sum()
        info["median_error"]=np.sqrt(np.median(variance))
        info["background"]=np.median(background)
        info["median_aperture"]=np.median(ap)
        # For maps omit any pixel that is not defined on the same set of dates.
        # This never alters the signal extraction or the retained time stamps.
        defined=np.isfinite(pixels).all(axis=0)
        info["defined"]=defined.sum()
        pixels[:,~defined]=0.
        return info,(t[keep],ap,center,pixels,defined,np.sqrt(variance),w,background,keep)

def centroid(m,w,a,info):
    # Angular offsets on a tangent plane. Offset directions are east and north.
    inner=np.maximum(abs(X-info["xc"]),abs(Y-info["yc"]))<=2
    r=np.maximum(0,np.nan_to_num(m,nan=0.))*inner
    if r.sum()<=0:
        return dict(x=np.nan,y=np.nan,east=np.nan,north=np.nan,offset=np.nan)
    x,y=(r*X).sum()/r.sum(),(r*Y).sum()/r.sum()
    ra,dec=w.all_pix2world([[x,y]],0)[0]
    east=((ra-a.ra+180)%360-180)*3600*np.cos(np.radians(a.dec))
    north=(dec-a.dec)*3600
    return dict(x=x,y=y,east=east,north=north,offset=np.hypot(east,north)/21)


def one(a):
    summary={k:getattr(a,k) for k in ["ogle","source_id","sector","camera","ccd","paired","role","first","second"]}
    summary["detector"]=str(a.camera)+"-"+str(a.ccd)
    summary["year"]=1+(a.sector-1)//13
    stamp={k:summary[k] for k in ["ogle","sector"]}
    info,inputs=cut(a)
    summary.update(info)
    summary["usable"]=inputs is not None
    if inputs is None:
        return summary,[],[]
    t,ap,center,pixels,defined,sigma,w,sky,keep=inputs
    side=frequencies(a.first,a.second)
    freqs=np.r_[a.first,a.second,side[0],side[1]]
    data=np.column_stack((ap,center,sky,pixels.reshape(len(t),-1)))
    coeff,formal,quoted,ref,ntrend=solve(t,data,freqs,sigma)
    summary.update(ntrend=ntrend,first_time=t.min(),last_time=t.max())
    noise=[]
    maps=[]
    for j,tag in enumerate(["A","B"]):
        start=2 if j==0 else 2+len(side[0])
        end=start+len(side[j])
        other=np.linalg.norm(coeff[start:end,:,0],axis=1)
        assert len(other)==len(side[j]) and len(other)>8
        rms=np.sqrt(np.mean(other**2))
        error=max(rms,formal[j],quoted[j])
        amp=np.linalg.norm(coeff[j,:,0])
        unit_phase=coeff[j,:,0]/amp if amp>0 else np.zeros(2)
        raw=coeff[j,:,3:].reshape(2,11,11)
        m=np.einsum("i,ijk->jk",unit_phase,raw)
        m[~defined]=np.nan
        dx=centroid(m,w,a,info)
        peak=np.unravel_index(np.nanargmax(m),m.shape)
        row=dict(amplitude=amp,center=np.linalg.norm(coeff[j,:,1]),
                 sky_amplitude=np.linalg.norm(coeff[j,:,2]),cosine=coeff[j,0,0],
                 sine=coeff[j,1,0],nside=len(other),rms=rms,
                 empirical=formal[j],formal=quoted[j],error=error,snr=amp/error if error>0 else np.nan,
                 peak_y=peak[0],peak_x=peak[1],peak=m[peak],**dx)
        summary.update({tag+"_"+k:v for k,v in row.items()})
        for f,b in zip(side[j],other,strict=True):
            noise.append(dict(**stamp,trial=tag,frequency=f,amplitude=b))
        for y,x in np.ndindex((11,11)):
            maps.append(dict(**stamp,trial=tag,y=y,x=x,projection=m[y,x],
                             cosine=raw[0,y,x] if defined[y,x] else np.nan,
                             sine=raw[1,y,x] if defined[y,x] else np.nan))
    CACHEFIT.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(CACHEFIT/f"{a.source_id}_{a.sector}.npz",t=t,ap=ap,sky=sky,center=center,
                        corrected=ref,median_frame=np.nanmedian(pixels,axis=0),keep=keep)
    return summary,noise,maps


def run(part):
    d=clocks(part)
    stats=[]
    sides=[]
    stamps=[]
    for a in d.itertuples():
        z,s,m=one(a)
        stats.append(z)
        sides.extend(s)
        stamps.extend(m)
        if len(stats)%10==0:
            print(len(stats),len(d),flush=True)
    if stats:
        t=pd.DataFrame(stats)
        print(part,len(t),"usable",t.usable.sum(),"kept",t.kept.sum(),"of",t.raw.sum())
        save(t,"sectors_"+part)
        # The extended run keeps large per-pixel and sideband arrays in the local cache.
        if part=="remaining":
            for tag,table in [("noise",sides),("maps",stamps)]:
                pd.DataFrame(table).to_parquet(CACHEFIT/(tag+"_remaining.parquet"),index=False)
        else:
            save(pd.DataFrame(sides),"noise_"+part)
            save(pd.DataFrame(stamps),"maps_"+part)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("part",choices=["control","pilot","remaining","new"])
    run(parser.parse_args().part)
