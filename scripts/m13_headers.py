"""Read only the ASDF YAML metadata for archive timing, flags and provenance."""
import csv
import hashlib
import re
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
import yaml
from astropy.time import Time
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from m13_stamps import ROOT,position

LOCAL=threading.local()


def header(row):
    name=row['fileSetName']
    url=f'https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/1055/L2/{name}_cal.asdf'
    if not hasattr(LOCAL,'session'):
        LOCAL.session=requests.Session()
        LOCAL.session.mount('https://', HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
    start=0
    buf=b''
    while b'\n...\n' not in buf:
        with LOCAL.session.get(url,headers={'Range':f'bytes={start}-{start+81919}'},timeout=60) as r:
            r.raise_for_status()
            if r.status_code!=206 or not r.headers['Content-Range'].startswith(f'bytes {start}-'):
                raise RuntimeError('Header range unsupported')
            buf+=r.content
        start=len(buf)
        if start>2000000:
            raise ValueError('Unexpected ASDF header size')
    buf=buf[:buf.index(b'\n...\n')+5]
    s=buf.decode('utf8')
    eph=yaml.safe_load(re.search(r'^    ephemeris: (\{[^}]+\})',s,re.M)[1])
    if eph['ephemeris_reference_frame']!='ICRS/BCRS':
        raise ValueError('Unexpected frame')
    exp=s.split('\n    exposure:\n',1)[1].split('\n    file_date:',1)[0]
    t1,t2=[Time(re.search(fr'^      {k}: !time/\S+ ([\dT:.\-]+)',exp,re.M)[1],scale='utc') for k in ['start_time','end_time']]
    mid=t1+(t2-t1)/2
    dt=(mid.mjd-eph['time'])*86400
    if abs(dt)>300:
        raise ValueError(f'Bad ephemeris time for {name}')
    xyz=np.array([eph['spatial_'+ax]+dt*eph['velocity_'+ax] for ax in 'xyz'])
    out=dict(dataset=name,version=r.headers.get('x-amz-version-id',''),etag=r.headers['ETag'].strip('"'),
             size=int(r.headers['Content-Range'].split('/')[1]),header_sha256=hashlib.sha256(buf).hexdigest(),
             utc_start=t1.isot,utc_end=t2.isot,mid_mjd_utc=mid.mjd,state_offset_s=dt,
             state_type=eph['type'])
    for label in ['G','E']:
        c=position(label,mid.mjd)
        out['bmjd_tdb_'+label]=mid.tdb.mjd+(xyz@c.cartesian.xyz.value)/299792.458/86400
    for k in ['data_problem','effective_exposure_time','engineering_quality','hga_move','truncated']:
        out[k]=re.search(fr'^      {k}: (.+)$',exp,re.M)[1]
    return out


def main():
    outpath=ROOT/'evidence/m13_headers.csv'
    saved={}
    if outpath.exists():
        with outpath.open() as f:
            saved={r['dataset']:r for r in csv.DictReader(f)}
    with (ROOT/'evidence/m13_inventory.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['fileSetName'] not in saved]
    with ThreadPoolExecutor(max_workers=6) as pool, outpath.open('a',newline='') as f:
        writer=None
        for i,r in enumerate(pool.map(header,rows)):
            if writer is None:
                writer=csv.DictWriter(f,fieldnames=list(r))
                if not saved: writer.writeheader()
            writer.writerow(r)
            if i%100==0:
                f.flush()
                print(i+len(saved),flush=True)


if __name__=='__main__':
    main()
