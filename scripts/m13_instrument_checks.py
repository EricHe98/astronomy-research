"""Test sensitivity of orbital fits to image quality and nearby variable sources."""
import argparse
import json

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from m13_reduce import ROOT,HALF,orbit
from m13_orbit import fit,independent_columns
from m13_validation import load


def image_quality(a,ms):
    peaks=a['neighbors']; nearest=cKDTree(peaks).query(peaks,k=2)[0][:,1]
    features=[]
    for (x,y),ds in zip(peaks,nearest):
        ix,iy=round(x),round(y)
        if ds<5 or min(ix,iy,2*HALF-ix,2*HALF-iy)<6 or np.hypot(x-HALF,y-HALF)<10 or a['ref'][iy,ix]<.7:continue
        dy,dx=np.mgrid[iy-4:iy+5,ix-4:ix+5];dx=dx-x;dy=dy-y;r=np.hypot(dx,dy)
        cut=a['cube'][:,iy-4:iy+5,ix-4:ix+5];bkg=np.nanmedian(cut[:,r>3.5],axis=1)
        I=cut-bkg[:,None,None];good=np.isfinite(I[:,r<2.8]).all(axis=1)
        total=np.nansum(I[:,r<2.8],axis=1);good &= total>0
        measures=[np.nansum(I[:,r<1.4],axis=1)]
        for w in [dx,dy,dx**2-dy**2,2*dx*dy]:measures.append(np.nansum((I*w)[:,r<2.8],axis=1))
        v=np.column_stack(measures)/np.where(good,total,np.nan)[:,None]
        features.append(v-np.nanmedian(v,axis=0))
    med=np.nanmedian(features,axis=0)
    return np.column_stack([np.nan_to_num(med),[m['reg_dx'] for m in ms],[m['reg_dy'] for m in ms]]),len(features)


def run(month):
    a,ms,z,g,cs=load('G',month);y=a['flux'][0];ext,nstar=image_quality(a,ms)
    zz=independent_columns(np.column_stack([z,ext]))
    stress=fit(y,zz,cs,g)
    # Period scan is descriptive. The hypothesis and primary significance use
    # the fixed radio period. Free phase is appropriate at displaced periods.
    ok=np.isfinite(y);q=np.linalg.qr(independent_columns(z[ok]))[0];yr=y[ok]-q@(q.T@y[ok]);scan=[]
    for freq in np.linspace(.65,1.35,141):
        h=orbit(ms,.1205237188/freq)[ok];h-=q@(q.T@h);b=np.linalg.lstsq(h,yr,rcond=None)[0]
        scan.append(dict(relative_frequency=freq,improvement=float(np.dot(h@b,h@b)),amp_uJy=float(np.linalg.norm(b))))
    pd.DataFrame(scan).to_csv(ROOT/f'evidence/m13_G_{month}_period_scan.csv',index=False)
    ref=fit(y,z,cs,g);improvement=np.array([r['improvement'] for r in scan]);peak=int(np.argmax(improvement))
    nearby=[]
    for j,((x,ypos),c) in enumerate(zip(a['xy'][1:],a['flux'][1:])):
        dist=np.hypot(*(a['neighbors']-[x,ypos]).T).min()
        bg=np.nanmedian(a['ref'][ypos-2:ypos+3,x-2:x+3]);res=fit(c,z,cs,g)
        if res and 1.6<=dist<=4. and .18<=bg<=.9:nearby.append(res['snr'])
    out=dict(image_quality_stars=nstar,fit_with_psf_shape_centroid_and_registration_terms=stress,
             matched_control_count=len(nearby),matched_control_exceedances=int(np.sum(np.array(nearby)>=ref['snr'])),
             matched_control_max_snr=float(max(nearby)),best_relative_frequency=scan[peak]['relative_frequency'],
             radio_period_fraction_of_peak=float(improvement[70]/improvement[peak]))
    (ROOT/f'evidence/m13_G_{month}_systematics.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--month',choices=['10','11'],required=True);run(p.parse_args().month)
