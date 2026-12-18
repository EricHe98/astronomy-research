"""Compare archive cutouts to the full detector and its field to Gaia DR3."""
import csv
import hashlib
import json
from pathlib import Path

import asdf
import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data/raw'
DATASET='r0105501001001003001_0001_wfi02_f146'


def main(november=False):
    dataset='r0105502001001008001_0001_wfi14_f146' if november else DATASET
    path=RAW/f'{dataset}_cal.asdf'
    stamp_path=ROOT/f'data/cache/stamps/G_97_{dataset}.npz'
    with np.load(stamp_path) as stamp, asdf.open(path) as f:
        m=json.loads(str(stamp['metadata']))
        r=f['roman']
        y,x=m['y0'],m['x0']
        checks={k:np.array_equal(r[k][y:y+97,x:x+97],stamp[k],equal_nan=True) for k in ('data','err','dq','dq2')}
        if not all(checks.values()):
            raise ValueError(checks)
        stars=[]
        for line in (RAW/'m13g_gaia.tsv').read_text().splitlines():
            if line[:1].isdigit():
                stars.append([float(a) if a.strip() else np.nan for a in line.split('\t')[1:]])
        ra,dec,pmra,pmdec,g,ruwe=np.array(stars).T
        sky=SkyCoord(ra,dec,unit='deg')
        years=(m['mjd_utc']-57388.5)/365.25
        pos=sky.spherical_offsets_by(np.nan_to_num(pmra)*years*u.mas,np.nan_to_num(pmdec)*years*u.mas)
        xx,yy=r['meta']['wcs'].invert(pos.ra.deg,pos.dec.deg,with_bounding_box=False)
        xy=np.column_stack([xx,yy])
        distances=cKDTree(xy).query(xy,k=2)[0][:,1]
        refmask=(distances>9)&(g>15)&(g<19)&(ruwe<1.4)&np.isfinite(pmra+pmdec)
        if november:
            refmask &= np.hypot(xx-m['x'],yy-m['y'])>35
        science=np.array(r['data'])
        dq=np.array(r['dq'])
        offsets=[]
        for px,py in xy[refmask]:
            ix,iy=round(px),round(py)
            a=science[iy-4:iy+5,ix-4:ix+5]
            flags=dq[iy-4:iy+5,ix-4:ix+5]
            if a.shape!=(9,9) or np.any(flags[3:6,3:6]&3):
                continue
            # WFI PSF core centroid above a locally estimated background.
            dy,dx=np.mgrid[-4:5,-4:5]
            bkg=np.nanmedian(a[np.hypot(dx,dy)>3.5])
            w=np.where((np.hypot(dx,dy)<=2.5)&((flags&3)==0),np.maximum(0,a-bkg),0)
            if np.isfinite(w.sum()) and w.sum()>0:
                offsets.append([ix+np.sum(w*dx)/w.sum()-px,iy+np.sum(w*dy)/w.sum()-py])
        offsets=np.asarray(offsets)
        if len(offsets)<10:
            raise ValueError('Insufficient field stars')
        med=np.median(offsets,axis=0)
        with path.open('rb') as stream:
            sha=hashlib.file_digest(stream,'sha256').hexdigest()
        result=dict(dataset=dataset,full_sha256=sha,plane_equality=checks,gaia_catalog_sources=len(stars),
                    gaia_selected=int(refmask.sum()),gaia_centroids=len(offsets),median_delta_xy_pix=med.tolist(),
                    median_residual_norm_pix=float(np.median(np.linalg.norm(offsets-med,axis=1))),
                    radio_center_xy=[m['x'],m['y']],bytes_full=path.stat().st_size,
                    bytes_range=m['transferred_bytes'],bytes_stamp=stamp_path.stat().st_size,
                    dn_per_sec_to_microjy=m['photom']*m['pixel_area_sr']*1e12,
                    bary_delay_s=m['bary_delay_s'])
    print(json.dumps(result,indent=2))
    output='m13_nov_gaia.json' if november else 'm13_pilot.json'
    (ROOT/'evidence'/output).write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--november',action='store_true')
    main(parser.parse_args().november)
