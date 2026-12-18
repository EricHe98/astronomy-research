"""Empirical, single-stack optical sensitivity at the Roman pulsar position."""
import hashlib
import json

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage,spatial

from m13_hubble import BASE,fetch_range
from m13_stamps import ROOT


def stack(band,x,y,half=180):
    name=f'hlsp_hugs_hst_acs-wfc_ngc6205_{band.lower()}_v1_stack-0140s.fits'
    dest=ROOT/f'data/cache/{band}_{half}_hugs.npz'
    if dest.exists():
        with np.load(dest) as a:return a['image'],a['origin'],json.loads(str(a['meta']))
    buf=fetch_range(BASE+name,0,5759);hdr=fits.Header.fromstring(buf.decode('ascii'),sep='')
    end=next(i for i in range(0,len(buf),80) if buf[i:i+8]==b'END     ')+80
    origin=np.rint([x,y]).astype(int)-half
    x0,y0=origin;n=2*half+1;nx=hdr['NAXIS1']
    lo=((end+2879)//2880)*2880+(nx*y0+x0)*4
    raw=fetch_range(BASE+name,lo,lo+((n-1)*nx+n)*4-1)
    flat=np.frombuffer(raw,dtype='>f4');image=np.stack([flat[j*nx:j*nx+n] for j in range(n)])
    meta=dict(url=BASE+name,obs_start=hdr['EXPSTART'],obs_end=hdr['EXPEND'],
              cutout_sha256=hashlib.sha256(image.tobytes()).hexdigest())
    np.savez_compressed(dest,image=image,origin=origin,meta=json.dumps(meta));return image,origin,meta


def apertures(image,x,y):
    # Subpixel aperture of radius 2 pixels with a local 4-to-6 pixel sky.
    # Fractional area from a regular 6-by-6 subpixel grid.
    ix,iy=round(x),round(y); gy,gx=np.mgrid[iy-6:iy+7,ix-6:ix+7];dx=gx-x;dy=gy-y
    p=image[iy-6:iy+7,ix-6:ix+7];dist=np.hypot(dx,dy)
    if p.shape!=(13,13) or np.mean(p==0)>.3:return np.nan
    bg=np.median(p[(dist>4)&(dist<6)])
    off=(np.arange(6)+.5)/6-.5
    w=np.mean((dx[:,:,None,None]+off[None,None,:,None])**2+(dy[:,:,None,None]+off[None,None,None,:])**2<=4,axis=(2,3))
    return float(np.sum((p-bg)*w))


def measure(band,cat,target):
    image,org,meta=stack(band,*target)
    xy=cat[['x','y']].to_numpy()-1-org
    keep=np.all((xy>8)&(xy<image.shape[0]-9),axis=1);xy=xy[keep];mag=cat[band.lower()].to_numpy()[keep]
    tree=spatial.cKDTree(xy);near=tree.query(xy,k=2)[0][:,1]
    use=(near>6)&(mag>18)&(mag<23)
    shifts=[]
    for x,y in xy[use]:
        ix,iy=round(x),round(y);p=image[iy-3:iy+4,ix-3:ix+4];dy,dx=np.mgrid[-3:4,-3:4]
        w=np.maximum(p-np.median(p[np.hypot(dx,dy)>2.5]),0)*np.exp(-((dx+ix-x)**2+(dy+iy-y)**2)/4)
        if w.sum()>0:shifts.append([ix+(w*dx).sum()/w.sum()-x,iy+(w*dy).sum()/w.sum()-y])
    shift=np.median(shifts,axis=0);xy+=shift
    target_local=target-org+shift
    counts=np.array([apertures(image,x,y) for x,y in xy[use]])
    valid=np.isfinite(counts)&(counts>0);zp=mag[use][valid]+2.5*np.log10(counts[valid]);zp0=np.median(zp)
    tree=spatial.cKDTree(xy)
    target_dist,target_idx=tree.query(target_local)
    # Compare unused aperture centers with a cataloged neighbor at a similar
    # angular distance and brightness. Exclude all catalog sources inside the
    # minimum distance and sample a regular grid more widely spaced than the aperture.
    blank=[]
    for y in range(9,image.shape[0]-9,5):
        for x in range(9,image.shape[1]-9,5):
            dist,idx=tree.query([x,y])
            if .7*target_dist<dist<1.4*target_dist and abs(mag[idx]-mag[target_idx])<1.25 and np.hypot(*(target_local-[x,y]))>12:
                c=apertures(image,x,y)
                if np.isfinite(c):blank.append(c)
    counts_at_target=apertures(image,*target_local)
    q05,q50,q95=np.percentile(blank,[5,50,95]);limit=counts_at_target-q05
    meta.update(band=band,radius_pix=2,calibrators=len(zp),zeropoint=float(zp0),
                zeropoint_mad_mag=float(1.4826*np.median(abs(zp-zp0))),xy_shift_pix=shift.tolist(),
                target_xy=target_local.tolist(),target_nearest_distance_pix=float(target_dist),
                target_nearest_mag=float(mag[target_idx]),matched_apertures=len(blank),
                target_counts=counts_at_target,blank_q05_q50_q95=[float(q05),float(q50),float(q95)],
                empirical_one_sided_p=(1+np.count_nonzero(blank>=np.float64(counts_at_target)))/(1+len(blank)),
                empirical_95pct_flux_upper_counts=float(limit),
                empirical_95pct_mag_bound=float(zp0-2.5*np.log10(limit)) if limit>0 else None)
    return meta


def main():
    near=pd.read_csv(ROOT/'evidence/m13_hugs_neighbors.csv')
    A=np.column_stack([np.ones(len(near)),near.east_arcsec,near.north_arcsec])
    # HUGS master-frame positions are one based.
    target=np.linalg.lstsq(A,near[['x','y']].to_numpy()-1,rcond=None)[0][0]
    cat=pd.read_csv(ROOT/'data/raw/hugs_ngc6205_meth1.txt',sep=r'\s+',comment='#',header=None,usecols=[0,1,20,26]);cat.columns=['x','y','f606w','f814w']
    out=[measure(b,cat,target) for b in ['F606W','F814W']]
    (ROOT/'evidence/m13_hst_optical.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))


if __name__=='__main__':main()
