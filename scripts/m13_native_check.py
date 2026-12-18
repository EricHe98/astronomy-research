"""Supplementary November extraction on original pixels with HST neighbor priors."""
import json
import numpy as np
import pandas as pd
from scipy import ndimage

from m13_reduce import ROOT,orbit,psf_template
from m13_orbit import fit,independent_columns
from m13_validation import load,exact_block_p


def main():
    a,ms,_,group,cs=load('G','11')
    xy=np.array([[m['x'],m['y']] for m in ms]); center=np.rint(np.median(xy,axis=0)).astype(int)
    gaia=json.loads((ROOT/'evidence/m13_nov_gaia.json').read_text());delta=np.array(gaia['median_delta_xy_pix'])
    hst=pd.read_csv(ROOT/'evidence/m13_hugs_neighbors.csv')
    src=hst[(hst.separation_arcsec<.62)&(hst.f814w<22.5)&(hst.f814w>0)][['east_arcsec','north_arcsec']].to_numpy()
    science=[];error=[]
    for m in ms:
        with np.load(ROOT/f'data/cache/stamps/G_97_{m["dataset"]}.npz') as f:
            x,y=center-[m['x0'],m['y0']];ys=slice(y-36,y+37);xs=slice(x-36,x+37)
            factor=m['photom']*m['pixel_area_sr']*1e12
            d=f['data'][ys,xs]*factor;e=f['err'][ys,xs].astype(float)*factor
            flags=f['dq'][ys,xs]
            # Additional rejection of jumps, dropout and unreliable detector pixels.
            reject=1|2|4|8|16|(1<<13)|(1<<15)|(1<<16)|(1<<24)|(1<<30)
            ok=np.isfinite(d+e)&(e>0)&((flags&reject)==0)&(f['dq2'][ys,xs]==0)
            science.append(np.where(ok,d,np.nan));error.append(np.where(ok,e,np.nan))
    cube=np.array(science);errors=np.array(error);ref=np.nanmedian(cube,axis=0)
    psf,n=psf_template(ref); residual=cube-ref
    yy,xx=np.mgrid[-36:37,-36:37];train=(np.hypot(xx,yy)>12)&(np.isfinite(cube).mean(axis=0)>.75)
    train &= ref>np.nanmedian(ref[train])
    rr=residual[:,train];scale=np.maximum(np.nanmedian(abs(rr),axis=0)*1.4826,.01)
    rr=np.nan_to_num(np.clip(rr/scale,-4,4));_,ev=np.linalg.eigh(rr@rr.T/rr.shape[1])
    dx,dy=(xy-np.median(xy,axis=0)).T
    z=independent_columns(np.column_stack([np.eye(len(np.unique(group)))[group],dx,dy,dx*dx,dy*dy,dx*dy,ev[:,-2:]]))
    flux=[];gy,gx=np.mgrid[-4:5,-4:5]
    for i,m in enumerate(ms):
        shift=xy[i]-center+delta;sep=np.linalg.solve(m['plate'],src.T).T
        profiles=[ndimage.map_coordinates(psf,[6+gy-py,6+gx-px],order=3,mode='constant').ravel() for px,py in np.vstack([shift,sep+shift])]
        model=np.column_stack([*profiles,np.ones(81),gx.ravel(),gy.ravel()]);y=residual[i,32:41,32:41].ravel();err=errors[i,32:41,32:41].ravel()
        ok=np.isfinite(y+err)
        if ok.sum()<30 or (model[ok,0]**2).sum()<.6*(model[:,0]**2).sum():flux.append(np.nan);continue
        flux.append(np.linalg.lstsq(model[ok]/err[ok,None],y[ok]/err[ok],rcond=None)[0][0])
    flux=np.array(flux);result=fit(flux,z,cs,group)
    out=dict(psf_stars=n,method='Original detector pixels, HST positions, strict DQ, formal pixel-error weights and two ensemble trends',
             fit=result,block_p=exact_block_p(flux,z,cs,group) if result else None)
    (ROOT/'evidence/m13_nov_native_fit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)


if __name__=='__main__':main()
