"""Collect radio-position stamps and local astrometry from selected Roman exposures."""
import argparse
import csv
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time

from roman_cutout import RomanImage

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / 'data/cache/stamps'
SEEDS = {r['object'][-1]:r for r in csv.DictReader((ROOT/'seeds/m13.csv').read_text().splitlines())}


def position(label, mjd):
    r = SEEDS[label]
    c = SkyCoord(r['ra_j2000_hms'], r['dec_j2000_dms'], unit=(u.hourangle,u.deg))
    # Cluster proper motion used in Stinga (2026), from Vasiliev & Baumgardt.
    epoch = 60256.228538 if label == 'G' else 58397.0
    years = (mjd-epoch)/365.25
    return c.spherical_offsets_by(-3.149*years*u.mas, -2.574*years*u.mas)


def get_stamp(row,label,side,control=False):
    dataset = row['fileSetName']
    field = label+'control' if control else label
    dest = CACHE/f'{field}_{side}_{dataset}.npz'
    if dest.exists():
        return
    image = RomanImage(dataset)
    try:
        if row.get('version') and (image.version!=row['version'] or image.etag.strip('"')!=row['etag']):
            raise ValueError(f'Archive version changed for {dataset}')
        meta = image.meta
        exp = meta['exposure']
        t1,t2 = exp['start_time'],exp['end_time']
        mid = t1 + (t2-t1)/2
        assert mid.scale=='utc'
        radio = position(label,mid.mjd)
        c = radio.spherical_offsets_by(16*u.arcsec,0*u.arcsec) if control else radio
        eph = meta['ephemeris']
        if eph['ephemeris_reference_frame'] != 'ICRS/BCRS':
            raise ValueError('Unexpected observer frame')
        dt = (mid.mjd-eph['time'])*86400
        if abs(dt)>300:
            raise ValueError('Spacecraft state too far from exposure')
        xyz = np.array([eph['spatial_'+ax] + dt*eph['velocity_'+ax] for ax in 'xyz'])
        delay = xyz @ radio.cartesian.xyz.value / 299792.458
        wcs=meta['wcs']
        x,y=map(float,wcs.invert(c.ra.deg,c.dec.deg,with_bounding_box=False))
        x0,y0=int(round(x))-side//2,int(round(y))-side//2
        if control:
            rx,ry=wcs.invert(radio.ra.deg,radio.dec.deg,with_bounding_box=False)
            separation=np.hypot(max(x0-rx,0,rx-(x0+side-1)),max(y0-ry,0,ry-(y0+side-1)))
            if separation<40:
                raise ValueError('Control field approaches the target')
        # Corners near an edge are retained only if the full stamp fits.
        if min(x0,y0)<0 or max(x0,y0)+side>4088:
            dest.with_suffix('.edge').write_text(f'{x} {y}\n')
            return
        ra,dec = wcs(np.array([x,x+1,x]),np.array([y,y,y+1]))
        sky = SkyCoord(ra,dec,unit='deg')
        east,north = sky[0].spherical_offsets_to(sky[1:])
        plate = np.array([east.arcsec,north.arcsec])
        photo=meta['photometry']
        metadata = dict(dataset=dataset, label=field, x=x, y=y, x0=x0,y0=y0,
                        mjd_utc=mid.mjd, bmjd_tdb=mid.tdb.mjd+delay/86400,
                        bary_delay_s=delay, state_offset_s=dt,plate=plate.tolist(),
                        roundtrip_mas=c.separation(sky[0]).mas,
                        effective_s=exp['effective_exposure_time'],engineering=exp['engineering_quality'],
                        truncated=bool(exp['truncated']), hga_move=bool(exp['hga_move']),
                        photom=float(photo['conversion_megajanskys']),pixel_area_sr=float(photo['pixel_area']),
                        photom_err=float(photo['conversion_megajanskys_uncertainty']),
                        source_etag=image.etag, source_version=image.version,
                        size=image.size,header_sha256=image.header_hash,
                        pipeline=meta['calibration_software_version'],crds=meta['ref_file']['crds']['context'],
                        wcs_fit=meta.get('wcs_fit_results',{}).get('status','unknown'),
                        wcs_name=wcs.name,readout=exp['ma_table_name'])
        arrays = {k:image.patch(k,x0,y0,side) for k in ['data','err','dq','dq2']}
        metadata['transferred_bytes'] = image.transferred
        metadata['cutout_sha256'] = {k:hashlib.sha256(v.tobytes()).hexdigest() for k,v in arrays.items()}
        tmp=dest.with_suffix('.tmp.npz')
        np.savez_compressed(tmp, metadata=json.dumps(metadata), **arrays)
        tmp.replace(dest)
    finally:
        image.close()


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--target',choices=['G','E'],default='G')
    ap.add_argument('--month',choices=['10','11'],required=True)
    ap.add_argument('--filter',default='F146')
    ap.add_argument('--side',type=int,default=97)
    ap.add_argument('--control-field',action='store_true')
    ap.add_argument('--long-visits',action='store_true')
    ap.add_argument('--stride',type=int,default=1)
    ap.add_argument('--limit',type=int)
    ap.add_argument('--workers',type=int,default=6)
    a=ap.parse_args()
    CACHE.mkdir(exist_ok=True,parents=True)
    with (ROOT/'evidence/m13_inventory.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r[a.target]=='1' and r['optical_element']==a.filter
              and r['exposure_start_time'][5:7]==a.month]
    rows=sorted(rows,key=lambda r:r['exposure_start_time'])[::a.stride][:a.limit]
    if a.long_visits:
        rows=[r for r in rows if r['detector']=='WFI14' and 8<=int(r['visit_id'][13:16])<=15 and r['exposure_start_time'][5:7]=='11']
    ledger=ROOT/'evidence/m13_headers.csv'
    if ledger.exists():
        with ledger.open() as f:
            versions={r['dataset']:r for r in csv.DictReader(f)}
        for r in rows:
            header=versions[r['fileSetName']]
            r.update(version=header['version'],etag=header['etag'])
    def process(row):
        try:
            get_stamp(row,a.target,a.side,a.control_field)
        except Exception as exc:
            return (row['fileSetName'],repr(exc))
    failures=[]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        for i,result in enumerate(pool.map(process,rows),1):
            if result:
                print(result,flush=True)
                failures.append(result)
            if i%50==0:
                print(f'{i}/{len(rows)}',flush=True)
    if failures:
        raise SystemExit(f'{len(failures)} failed')


if __name__=='__main__':
    main()
