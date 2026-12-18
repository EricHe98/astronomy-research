"""Register F146 stamps, model common image variations, and fit orbital flux maps.

Arrays are registered in detector pixels of the first accepted stamp. Output
fluxes refer to the empirical PSF normalized inside its five-pixel aperture.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import ndimage, spatial

ROOT=Path(__file__).resolve().parents[1]
PERIOD=0.1205237188
T0=60256.359652
HALF=40
GRID=np.indices((2*HALF+1,2*HALF+1),dtype=float)[::-1]-HALF


def peaks(data, valid):
    """Centroid well-measured local maxima with a small fixed aperture."""
    fill=np.where(valid,data,np.nanmedian(data[valid]))
    bg=ndimage.median_filter(fill,size=7)
    points=np.argwhere((fill==ndimage.maximum_filter(fill,7)) & (fill>bg*1.45+0.1) & valid)
    keep=[]
    for iy,ix in points:
        if min(iy,ix,* (np.array(fill.shape)-1-[iy,ix]))<4:
            continue
        d=fill[iy-2:iy+3,ix-2:ix+3]
        if not valid[iy-1:iy+2,ix-1:ix+2].all():
            continue
        dy,dx=np.mgrid[-2:3,-2:3]
        w=np.maximum(d-np.percentile(d,20),0)*np.exp(-(dx**2+dy**2)/3)
        if w.sum()>0:
            keep.append([ix+(dx*w).sum()/w.sum(),iy+(dy*w).sum()/w.sum()])
    return np.array(keep)


def project(data,valid,xy,order=3):
    # Mask before interpolation. Keep away from defective pixels in the core of
    # the kernel. Masked samples have no weight in the later regression.
    nearest=ndimage.distance_transform_edt(~valid,return_distances=False,return_indices=True)
    clean=data[tuple(nearest)]
    image=ndimage.map_coordinates(clean,xy[::-1],order=order,mode='nearest')
    coverage=ndimage.map_coordinates(valid.astype(float),xy[::-1],order=1,mode='constant')
    return np.where(coverage>.98,image,np.nan)


def align(paths):
    metas=[]
    frames=[]
    reference=None
    for path in paths:
        with np.load(path) as a:
            m=json.loads(str(a['metadata']))
            if m['engineering']!='OK' or m['truncated'] or m['hga_move']:
                continue
            d=a['data']*m['photom']*m['pixel_area_sr']*1e12
            valid=(np.isfinite(d) & np.isfinite(a['err']) & (a['err']>0) & ((a['dq']&3)==0))
        center=np.array([m['x']-m['x0'],m['y']-m['y0']])
        plate=np.array(m['plate'])
        if reference is None:
            reference=plate
        transform=np.linalg.solve(plate,reference)
        stars=peaks(d,valid)
        if len(stars)<8:
            continue
        xyref=np.linalg.solve(transform,(stars-center).T).T
        if not frames:
            fixed=xyref
        distances,which=spatial.cKDTree(xyref).query(fixed)
        matched=distances<.85
        if matched.sum()<8:
            continue
        dx,dy=np.median((xyref[which]-fixed)[matched],axis=0)
        grid=(transform @ (GRID.reshape(2,-1)+np.array([[dx],[dy]]))).reshape(GRID.shape)
        xy=grid+center[:,None,None]
        frames.append(project(d,valid,xy).astype('float32'))
        m.update(reg_dx=dx,reg_dy=dy,reg_stars=int(matched.sum()),
                 reg_rms=float(np.median(np.hypot(*((xyref[which]-fixed)[matched]-[dx,dy]).T))))
        metas.append(m)
    return np.array(frames),metas,reference


def robust_scale(a,axis=0):
    center=np.nanmedian(a,axis=axis,keepdims=True)
    return 1.4826*np.nanmedian(abs(a-center),axis=axis)


def nuisance(cube,metas):
    nt=len(cube)
    shape=cube.shape[1:]
    flat=cube.reshape(nt,-1)
    median=np.nanmedian(flat,axis=0)
    mask=(np.isfinite(flat).mean(axis=0)>.85)&(np.hypot(*GRID).ravel()>10)
    # Bright-source wings constrain registration, focus, and undersampling.
    mask &= median>np.nanpercentile(median[mask],60)
    delta=flat[:,mask]-median[mask]
    scale=np.maximum(.01,robust_scale(delta))
    z=np.nan_to_num(np.clip(delta/scale,-5,5))
    eig,vec=np.linalg.eigh(z@z.T/z.shape[1])
    features=[np.ones(nt),*vec[:,-4:].T]
    for ax in ['x','y']:
        subpix=np.array([m[ax] for m in metas])*2*np.pi
        features.extend([np.cos(subpix),np.sin(subpix)])
    return np.column_stack(features)


def orbit(metas,period=PERIOD):
    phase=(np.array([m['bmjd_tdb'] for m in metas])-T0)/period % 1
    atten=np.sinc(np.array([m['effective_s'] for m in metas])/(86400*period))
    return np.column_stack([np.cos(2*np.pi*phase)*atten,np.sin(2*np.pi*phase)*atten])


def psf_template(ref, subset=None):
    valid=np.isfinite(ref)
    points=peaks(ref,valid)
    distances=spatial.cKDTree(points).query(points,k=2)[0][:,1]
    gy,gx=np.mgrid[-6:7,-6:7]
    radius=np.hypot(gx,gy)
    patches=[]
    for (x,y),dist in zip(points,distances):
        if dist<5 or min(x,y,ref.shape[0]-1-x,ref.shape[0]-1-y)<8 or np.hypot(x-HALF,y-HALF)<8:
            continue
        p=project(ref,valid,np.array([gx+x,gy+y]),order=3)
        p-=np.nanmedian(p[radius>5])
        total=np.nansum(p[radius<=5]); peak=p[6,6]
        if total>0 and peak>.6 and np.isfinite(peak) and .045<peak/total<.65:
            patches.append(p/total)
    if subset is not None:
        patches=patches[subset::2]
    if len(patches)<3:
        raise ValueError(f'Only {len(patches)} PSF stars')
    kernel=np.nanmedian(patches,axis=0)
    kernel-=np.nanmedian(kernel[radius>5])
    kernel=np.nan_to_num(kernel)
    kernel/=kernel[radius<=5].sum()
    return kernel,len(patches)


def flux_series(cube,ref,psf,x,y,neighbors):
    # Simultaneous fixed-position PSF fit for variable flux of the tested
    # source and bright neighbors on registered, reference-subtracted images.
    ix,iy=round(x),round(y)
    yslice=slice(iy-3,iy+4); xslice=slice(ix-3,ix+4)
    gy,gx=np.mgrid[iy-3:iy+4,ix-3:ix+4]
    local=neighbors[(np.hypot(neighbors[:,0]-x,neighbors[:,1]-y)>1.6)&
                    (np.hypot(neighbors[:,0]-x,neighbors[:,1]-y)<5.25)]
    def profile(px,py):
        return ndimage.map_coordinates(psf,[6+gy-py,6+gx-px],order=3,mode='constant').ravel()
    design=np.column_stack([profile(x,y),*[profile(*p) for p in local],np.ones(49),
                            (gx-ix).ravel(),(gy-iy).ravel()])
    delta=(cube[:,yslice,xslice]-ref[yslice,xslice]).reshape(len(cube),-1)
    q=np.maximum(robust_scale(delta),.007)
    weights=1/np.where(np.isfinite(q),q,1)**2
    # Group equal masks to avoid a separate matrix inversion for every frame.
    masks,groups=np.unique(np.isfinite(delta),axis=0,return_inverse=True)
    flux=np.full(len(cube),np.nan)
    for i,good in enumerate(masks):
        if good.sum()<30 or np.sum(design[good,0]**2)<.65*np.sum(design[:,0]**2):
            continue
        weighted=design[good]*np.sqrt(weights[good,None])
        if np.linalg.cond(weighted)>3000:
            continue
        estimator=np.linalg.pinv(weighted)[0]*np.sqrt(weights[good])
        flux[groups==i]=delta[groups==i][:,good]@estimator
    return flux


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--field',choices=['G','Gcontrol'],required=True)
    ap.add_argument('--month',choices=['10','11'],required=True)
    args=ap.parse_args()
    detector={'10':'wfi02','11':'wfi14'}[args.month]
    paths=sorted((ROOT/'data/cache/stamps').glob(f'{args.field}_97_*_{detector}_f146.npz'))
    if args.month=='11':
        paths=[p for p in paths if 8<=int(p.name.split('_')[2][14:17])<=15]
    cube,metas,plate=align(paths)
    ref=np.nanmedian(cube,axis=0)
    psf,nstars=psf_template(ref)
    nuis=nuisance(cube,metas)
    neighbors=peaks(ref,np.isfinite(ref))
    # Primary radio location is fixed. Control-grid coordinates are selected
    # solely from geometry, without inspecting any orbital fit.
    pts=[[HALF,HALF]]+[[x,y] for y in range(7,75,4) for x in range(7,75,4) if np.hypot(x-HALF,y-HALF)>8]
    lightcurves=np.array([flux_series(cube,ref,psf,x,y,neighbors) for x,y in pts])
    path=ROOT/f'data/cache/{args.field}_{args.month}_registered.npz'
    np.savez_compressed(path, cube=cube,ref=ref,psf=psf,nstars=nstars,plate=plate,nuis=nuis,
                        xy=pts,neighbors=neighbors,flux=lightcurves,metas=json.dumps(metas))
    print(f'{len(metas)} images, {nstars} PSF stars, {len(pts)-1} control positions')


if __name__=='__main__':
    main()
