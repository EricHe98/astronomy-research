"""Measure F087 cross-epoch difference sensitivity on an offset field."""
import json

import numpy as np
from scipy import ndimage,signal

from m13_reduce import ROOT,GRID,HALF,align,psf_template,peaks,orbit


def convolve(image,kernel):
    valid=np.isfinite(image)
    kernel=np.maximum(kernel,0);kernel/=kernel.sum()
    coverage=signal.fftconvolve(valid.astype(float),kernel,mode='same')
    return np.where(coverage>.85,signal.fftconvolve(np.nan_to_num(image),kernel,mode='same')/np.maximum(coverage,.01),np.nan)


def screen():
    paths=sorted((ROOT/'data/cache/stamps').glob('Gcontrol_97_*_f087.npz'))
    cube,metas,plate=align(paths)
    m1=np.array([m['dataset'].startswith('r0105501') for m in metas]);m2=~m1
    if min(m1.sum(),m2.sum())<3:raise ValueError('Too few usable frames')
    for i,m in enumerate(metas):cube[i]*=abs(np.linalg.det(plate)/np.linalg.det(m['plate']))
    refs=[np.nanmedian(cube[m],axis=0) for m in (m1,m2)]
    kernels=[psf_template(r)[0] for r in refs]
    first,second=[convolve(r,k) for r,k in zip(refs,reversed(kernels))]
    good=np.isfinite(first+second)&(np.hypot(*GRID)>12)
    # Anchor the flux scale and background on the rest of the field. Linear
    # derivative terms absorb small residual differences in image registration.
    gy,gx=np.gradient(second)
    design=np.stack([second,gx,gy,np.ones_like(first)],axis=-1)
    good &= np.all(np.isfinite(design),axis=-1)
    for _ in range(4):
        coeff=np.linalg.lstsq(design[good],first[good],rcond=None)[0]
        resid=first-design@coeff
        scale=np.median(abs(resid[good]-np.median(resid[good])))*1.4826
        good &= abs(resid)<5*scale
    k=signal.fftconvolve(np.maximum(kernels[0],0),np.maximum(kernels[1],0),mode='full')
    k/=k.sum();z=k.shape[0]//2
    loc=peaks(np.nanmean(np.array(refs),axis=0),np.isfinite(first+second))
    noise=[]
    for y in range(10,72,4):
        for x in range(10,72,4):
            distances=np.hypot(*(loc-[x,y]).T)
            if not 1.6<=distances.min()<=4:continue
            bg=np.nanmedian(refs[0][y-2:y+3,x-2:x+3]);
            if not .08<bg<1.5:continue
            local=loc[(distances>1.6)&(distances<5.5)]
            gy,gx=np.mgrid[-4:5,-4:5];patch=resid[y-4:y+5,x-4:x+5]
            templates=[k[z+gy,z+gx]]+[ndimage.map_coordinates(k,[z+gy+y-py,z+gx+x-px],order=3) for px,py in local]
            X=np.stack(templates+[np.ones_like(gx),gx,gy],axis=-1)
            ok=np.isfinite(patch)
            if ok.sum()>60 and np.linalg.cond(X[ok])<3000:
                noise.append(float(np.linalg.lstsq(X[ok],patch[ok],rcond=None)[0][0]))
    cs=orbit(metas); contrast=float(-cs[m1,1].mean()+cs[m2,1].mean())
    out=dict(field='16 arcsec east',n_oct=int(m1.sum()),n_nov=int(m2.sum()),oct_minus_nov_heating_factor=contrast,
             matched_sites=len(noise),scale_ratio=float(coeff[0]),local_median_flux_difference=float(np.median(noise)),
             local_mad_sigma_uJy=float(1.4826*np.median(abs(noise-np.median(noise)))),
             q95_abs_delta_uJy=float(np.quantile(abs(noise-np.median(noise)),.95)))
    out['q95_equivalent_semi_amplitude_uJy']=out['q95_abs_delta_uJy']/abs(contrast)
    (ROOT/'evidence/m13_f087_control.json').write_text(json.dumps(out,indent=2)+'\n');print(out)


if __name__=='__main__':screen()
