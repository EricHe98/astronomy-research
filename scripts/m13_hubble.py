"""Check HST/ACS F814W coverage and register neighboring stars to Gaia DR3."""
import csv
import hashlib
import json
from pathlib import Path

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

from m13_stamps import ROOT,position

BASE='https://archive.stsci.edu/hlsps/hugs/ngc6205/'
CATALOG=BASE+'hlsp_hugs_hst_wfc3-uvis-acs-wfc_ngc6205_multi_v1_catalog-meth1.txt'
IMAGE=BASE+'hlsp_hugs_hst_acs-wfc_ngc6205_f814w_v1_stack-0140s.fits'


def fetch_range(url,lo,hi):
    with requests.get(url,headers={'Range':f'bytes={lo}-{hi}'},timeout=90) as r:
        r.raise_for_status()
        if r.status_code!=206 or r.headers['Content-Range'].split('/')[0]!=f'bytes {lo}-{hi}':
            raise ValueError('Bad FITS byte range')
        return r.content


def image_stamp():
    buf=fetch_range(IMAGE,0,5759)
    h=fits.Header.fromstring(buf.decode('ascii'),sep='')
    end=next(i for i in range(0,len(buf),80) if buf[i:i+8]==b'END     ')+80
    offset=((end+2879)//2880)*2880
    w=WCS(h); c=position('G',Time('J2015').mjd)
    cx,cy=map(float,w.world_to_pixel_values(c.ra.deg,c.dec.deg))
    half=80; x0,y0=round(cx)-half,round(cy)-half
    n=2*half+1; nx=h['NAXIS1']; assert h['BITPIX']==-32 and h['NAXIS']==2
    lo=offset+(nx*y0+x0)*4; hi=lo+((n-1)*nx+n)*4-1
    raw=fetch_range(IMAGE,lo,hi); flat=np.frombuffer(raw,dtype='>f4')
    data=np.stack([flat[j*nx:j*nx+n] for j in range(n)])
    wc=w.slice((slice(y0,y0+n),slice(x0,x0+n)))
    dest=ROOT/'data/cache/m13g_hugs_f814w.fits'
    fits.writeto(dest,data,wc.to_header(),overwrite=True)
    return dict(image=IMAGE,pixel_xy=[cx,cy],pixel_zero_fraction=float((data==0).mean()),
                image_cutout_sha256=hashlib.sha256(data.tobytes()).hexdigest(),obs_start=h['EXPSTART'],obs_end=h['EXPEND'])


def main():
    path=ROOT/'data/raw/hugs_ngc6205_meth1.txt'
    if not path.exists():
        with requests.get(CATALOG,stream=True,timeout=120) as r,path.with_suffix('.part').open('wb') as f:
            r.raise_for_status()
            for chunk in r.iter_content(2**20):f.write(chunk)
        path.with_suffix('.part').replace(path)
    idx=[0,1,20,26,30,31,33,34,35]
    cat=pd.read_csv(path,sep=r'\s+',comment='#',header=None,usecols=idx)
    cat.columns=['x','y','f606w','f814w','n814','good814','ra','dec','id']
    candidate=position('G',Time('J2015').mjd)
    def tangent(ra,dec):
        e,n=candidate.spherical_offsets_to(SkyCoord(ra,dec,unit='deg'))
        return np.column_stack([e.arcsec,n.arcsec])
    xy=tangent(cat.ra,cat.dec)
    near=np.hypot(*xy.T)<60
    cat=cat[near].reset_index(drop=True); xy=xy[near]
    ga=[]
    for line in (ROOT/'data/raw/m13g_gaia.tsv').read_text().splitlines():
        if line[:1].isdigit():ga.append([float(x) if x.strip() else np.nan for x in line.split('\t')[1:]])
    ra,dec,pmra,pmdec,g,ruwe=np.array(ga).T
    gm=(g>15)&(g<19)&(ruwe<1.4)&np.isfinite(pmra+pmdec)
    gaia=tangent(ra[gm],dec[gm])-np.column_stack([pmra[gm],pmdec[gm]])/1000
    dist,index=cKDTree(xy).query(gaia,k=2)
    ok=(dist[:,0]<.2)&(dist[:,1]>.35)
    matched=xy[index[:,0]]; A=np.column_stack([np.ones(len(ok)),matched])
    for _ in range(3):
        coeff=np.linalg.lstsq(A[ok],(gaia-matched)[ok],rcond=None)[0]
        residual=gaia-matched-A@coeff
        ok &= np.hypot(*residual.T)<.07
    xy+=np.column_stack([np.ones(len(xy)),xy])@coeff
    cat['east_arcsec']=xy[:,0];cat['north_arcsec']=xy[:,1];cat['separation_arcsec']=np.hypot(*xy.T)
    local=cat[cat.separation_arcsec<2].sort_values('separation_arcsec')
    local.to_csv(ROOT/'evidence/m13_hugs_neighbors.csv',index=False)
    product=image_stamp()
    with path.open('rb') as stream:product['catalog_sha256']=hashlib.file_digest(stream,'sha256').hexdigest()
    product.update(catalog=CATALOG,hugs_stars_60arcsec=len(cat),fit_gaia_stars=int(ok.sum()),
                   gaia_tie_offset_arcsec=coeff[0].tolist(),gaia_tie_med_residual_arcsec=float(np.median(np.hypot(*residual[ok].T))),
                   n_within_2arcsec=len(local))
    (ROOT/'evidence/m13_hugs.json').write_text(json.dumps(product,indent=2)+'\n')
    print(product);print(local[['id','separation_arcsec','f814w','good814']].head().to_string(index=False))


if __name__=='__main__':main()
