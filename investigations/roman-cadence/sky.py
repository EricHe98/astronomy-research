"""Measure where the light varies. A spatial check on the same photons as the Roman catalogue."""
import argparse
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter
from images import *
from align import path
from clockfit import design

PIX=.105  # tangent-plane grid, arcsec
R=18
Y,X=np.mgrid[-R:R+1,-R:R+1]
E,N=-X*PIX,Y*PIX
RAD=np.hypot(E,N)
FIELD=RAD<1.6


def stack(block,allow_jump=False,target=LEAD):
    rows=read("images_"+label_for(block,target))
    obs=read("visits")
    obs=obs[obs.date==block].sort_values("step")
    detector=int(read("targets").set_index("id").loc[target,block+"_det"])
    expected=obs.name.str.replace("_wfi11_",f"_wfi{detector:02}_",regex=False)
    assert expected.tolist()==rows.name.tolist()
    if detector==11:
        assert obs.header.tolist()==rows.header.tolist()
    flux=[]
    flags=[]
    for a in rows.itertuples():
        with np.load(cutout_dir(target)/(a.name+".npz")) as z:
            raw=z["data"].astype(float)
            reject=z["dq"]!=0
            if allow_jump:
                reject&=z["dq"]!=4
            bad=reject|~np.isfinite(raw+z["err"])|(z["err"]<=0)
        # Mask every output pixel whose bilinear stencil touches a rejected input.
        # Cubic interpolation uses a wider kernel, so first replace masked values.
        raw[bad]=np.nanmedian(raw[~bad])
        raw[bad]=median_filter(raw,3)[bad]
        xi,yi=np.einsum("ij,jkl->ikl",np.linalg.inv(json.loads(a.jac)),np.stack([E,N]))
        coords=[yi+a.y,xi+a.x]
        im=map_coordinates(raw,coords,order=3,cval=np.nan)
        veto=map_coordinates(bad.astype(float),coords,order=1,cval=1)>0
        im[veto]=np.nan
        im-=np.nanmedian(im[RAD>1.0])
        flux.append(im)
        flags.append(veto)
    cube=np.array(flux)
    rows["masked"]=np.mean(flags,axis=(1,2))
    return rows,obs.reset_index(drop=True),cube


def nuisance(rows,cube):
    # Relative detector offsets plus phase on the detector grid. Columns are shared by all sky pixels.
    cols=[]
    for c in ("x","y"):
        coord=rows[c].to_numpy()+rows[c+"0"].to_numpy()
        cols.append((coord-coord.mean())/coord.std())
        for k in (1,2):
            cols.extend([np.cos(2*np.pi*k*coord),np.sin(2*np.pi*k*coord)])
    basic=np.column_stack(cols)
    # Extra variability common to pixels outside the inner 0.6 arcsec.
    v=cube[:,(RAD>.6)&(RAD<1.7)]
    v=v[:,np.isfinite(v).mean(axis=0)>.8]
    v-=np.nanmedian(v,axis=0)
    scale=np.maximum(np.nanmedian(abs(v),axis=0)*1.4826,.05)
    norm=np.nan_to_num(np.clip(v/scale,-5.,5.))
    u=np.linalg.svd(norm,full_matrices=False)[0]
    return basic,np.column_stack([basic,u[:,:5]*np.sqrt(len(u))])


def model(t,cube,x,*,pointing_groups=False):
    """Robust fits per pixel, with exactly the same omissions on every sky position."""
    bins=[np.floor(t*24/h).astype(int) for h in [.5,2.]]
    if pointing_groups and len(t)>=3*108:
        bins.append(np.arange(len(t))//108)
    use=[np.r_[0,np.flatnonzero(np.diff(b))+1] for b in bins]
    result=np.full((1+sum(map(len,use)),4,*X.shape),np.nan)
    kept=np.zeros(X.shape,int)
    for iy,ix in zip(*np.where(RAD<1.88)):
        z=cube[:,iy,ix]
        w=np.isfinite(z).astype(float)
        kept[iy,ix]=w.sum()
        if w.sum()<.6*len(w):
            continue
        z=np.nan_to_num(z)
        beta=None
        for _ in range(3):
            b=np.linalg.lstsq(x*np.sqrt(w)[:,None],z*np.sqrt(w),rcond=1e-9)[0]
            r=abs(z-x@b)
            scale=1.4826*np.median(r[w>0])
            limit=max(2.5*scale,1.e-8)
            w=(w>0)*limit/np.maximum(r,limit)
        gram=x.T@(w[:,None]*x)
        rhs=x.T@(w*z)
        blocks=[gram[None,:,:]]
        values=[rhs[None,:]]
        for start in use:
            # Delete contiguous time groups. Keep the full-fit robust weights.
            end=np.r_[start[1:],len(z)]
            for a,b in zip(start,end):
                local=x[a:b].T*w[a:b]
                blocks.append((gram-local@x[a:b])[None,:,:])
                values.append((rhs-local@z[a:b])[None,:])
        try:
            beta=np.linalg.solve(np.concatenate(blocks),np.concatenate(values)[:,:,None])[:,:,0]
        except np.linalg.LinAlgError:
            continue
        result[:,:,iy,ix]=beta[:,[2,3,8,9]]
    return result,list(map(len,use)),kept


def peak(a):
    i,j=np.unravel_index(np.nanargmax(np.where(FIELD,a,np.nan)),a.shape)
    # Subpixel vertex in two orthogonal directions, with no catalogue prior.
    u=a[i,j]
    def delta(a,b):
        # If the three-point stencil crosses a masked pixel, retain the
        # winning grid coordinate. Do not move the peak to a cleaner star.
        if not np.isfinite(a+b):
            return 0.
        return np.clip(.5*(a-b)/min(a+b-2*u,-1.e-12),-.5,.5)
    east=E[i,j]-PIX*delta(a[i,j-1],a[i,j+1])
    north=N[i,j]+PIX*delta(a[i-1,j],a[i+1,j])
    return np.array([east,north]),i,j


def locate(q):
    maps=[]
    peaks=[]
    rows=[]
    for vec in [q[:2],q[2:]]:
        weight=gaussian_filter(np.isfinite(vec[0]).astype(float),.7)
        blur=gaussian_filter(np.nan_to_num(vec),(0,.7,.7))/np.maximum(weight,.3)
        amp=np.linalg.norm(blur,axis=0)
        amp[weight<.7]=np.nan
        p,i,j=peak(amp)
        signed=np.einsum("i,ijk->jk",blur[:,i,j]/amp[i,j],blur)
        rr=np.hypot(E-p[0],N-p[1])
        rival=np.where((rr>.3)&FIELD,amp,np.nan)
        y,x=np.unravel_index(np.nanargmax(rival),rival.shape)
        rows.append(dict(east=p[0],north=p[1],height=amp[i,j],rival=rival[y,x],
                         rival_ratio=rival[y,x]/amp[i,j],rival_east=E[y,x],rival_north=N[y,x],
                         min_signed=np.nanmin(signed[FIELD])))
        peaks.append(p)
        maps.extend([amp,signed])
    return np.stack(peaks),np.stack(maps),rows


def jk(p):
    return np.sqrt((len(p)-1)*np.var(p,axis=0).sum(axis=-1))


def analyse(block,allow_jump=False,target=LEAD,alternative="ground"):
    if target!=THIRD and alternative!="ground":
        raise ValueError("The ratio alternatives are only defined for 08808")
    prefix="" if alternative=="ground" else alternative+"_"
    tagname=prefix+label_for(block,target)+("_jump" if allow_jump else "")
    rows,obs,cube=stack(block,allow_jump,target)
    with np.load(path(target,block)) as a:
        j=tested_index(a,target,block)
        t0=read("targets").set_index("id").loc[target]
        ref=np.array([(a["ra"][j]-t0.ra)*np.cos(np.deg2rad(t0.dec)),a["dec"][j]-t0.dec])*3600
        zp=np.nan_to_num(a["zp"])
        cube*=10**(.4*zp[:,None,None])
    optical=read("optical").set_index("id").loc[target]
    t=(rows.hjd-rows.hjd.iloc[0]).to_numpy()
    fixed=optical.expected if optical.kind=="multimode" else optical.freq
    g={"ground":fixed,"ratio":optical.f0/.7801,"inverse":optical.f0*.7801}[alternative]
    terms=design(t,optical.f0,g)
    positions=[]
    drops=[]
    details=[]
    frames={}
    for tag,controls in zip(["pointing","field"],nuisance(rows,cube)):
        x=np.column_stack([terms,controls])
        q,groups,n=model(t,cube,x)
        points,images,stats=locate(q[0])
        positions.append(points)
        frames[tag]=images
        frames[tag+"_coeff"]=q[0]
        # Preserve every omission's unsmoothed coefficients for diagnostics in the cache.
        frames[tag+"_drop"]=q[1:]
        offset=1
        diff=points[1]-points[0]
        common=dict(visit=block,model=tag,n=len(t),condition=np.linalg.cond(x),
                    delta_e=diff[0],delta_n=diff[1],separation=np.linalg.norm(diff),
                    anchor_e=ref[0],anchor_n=ref[1])
        errs=[]
        for hours,size in zip([.5,2],groups):
            pos=np.array([locate(r)[0] for r in q[offset:offset+size]])
            for b,u in enumerate(pos):
                drops.append(dict(visit=block,model=tag,hours=hours,group=b,
                                  primary_e=u[0,0],primary_n=u[0,1],second_e=u[1,0],second_n=u[1,1]))
            offset+=size
            err=jk(pos)
            differr=jk(pos[:,1]-pos[:,0])
            errs.append(np.r_[err,differr])
            for i in (0,1):
                stats[i][f"jk_{hours}h"]=err[i]
            common[f"relative_jk_{hours}h"]=differr
        for i,label in enumerate(["primary","second"]):
            r=dict(**common,clock=label,**stats[i])
            r["to_anchor"]=np.linalg.norm(points[i]-ref)
            r["peak_jk"]=max(u[i] for u in errs)
            r["relative_jk"]=max(u[2] for u in errs)
            details.append(r)
    models=np.array(positions)
    shift=models[1]-models[0]
    spread=max(np.linalg.norm(shift,axis=1).max(),np.linalg.norm(shift[1]-shift[0]))
    for a in details:
        a["spread"]=spread
        a["error"]=max(.02,a["relative_jk"],a["peak_jk"],spread)
        a["screen"]=(a["to_anchor"]<.10 and a["separation"]+2*a["error"]<.15 and a["rival_ratio"]<.75)
    z=pd.DataFrame(details)
    save(z,"locations_"+tagname)
    save(pd.DataFrame(drops),"position_omissions_"+tagname)
    np.savez(C/("maps-"+tagname+".npz"),field_image=np.nanmedian(cube,axis=0),
             use=n,E=E,N=N,t=t,masked=rows.masked,**frames)
    print(z[["model","clock","east","north","to_anchor","separation","error","rival_ratio","screen"]].round(4).to_string(index=False))
    print("mask",rows.masked.describe().to_dict(),"all tests",z.screen.all())


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("block",choices=["early","late"])
    p.add_argument("--allow-jump",action="store_true")
    p.add_argument("--target",choices=TESTED,default=LEAD)
    p.add_argument("--alternative",choices=["ground","ratio","inverse"],default="ground")
    args=p.parse_args()
    analyse(args.block,args.allow_jump,args.target,args.alternative)
