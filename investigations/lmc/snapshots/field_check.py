"""Retrospective field diagnostic. No data from this step change the sample."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import sys

import numpy as np
import pandas as pd

from census import HERE, RR
from october_catalogues import path

sys.path.insert(0,str(HERE.parents[2]/"scripts"))
import hashlib
import re
import pyarrow.parquet as pq
import pyarrow.fs as fs
import requests
import yaml
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


from roman_cutout import RomanImage as BaseImage


class RomanImage(BaseImage):
    """Read only data, dq and err. Program 1008 lacks dq2. Leave the M13 reader unchanged."""
    def __init__(self, dataset, program=1055):
        self.url = (f'https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/'
                    f'{program}/L2/{dataset}_cal.asdf')
        self.session = requests.Session()
        self.session.mount('https://', HTTPAdapter(max_retries=Retry(
            total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])))
        self.transferred = 0
        self.version = None
        self.etag = None
        head = self.read(0, 2097152 if program==1008 else 131072)
        while b'\n...\n' not in head and len(head) < 4 * 1024**2:
            head += self.read(len(head), 131072)
        tree = head[:head.index(b'\n...\n') + 5]
        self.header_hash = hashlib.sha256(tree).hexdigest()
        index = self.read(self.size - 8192, 8192).split(b'#ASDF BLOCK INDEX\n')[-1]
        self.offsets = yaml.safe_load(index.decode('ascii'))
        self.planes = {}
        for key in ('data', 'dq', 'err'):
            m = re.search(rb'\n  '+key.encode()+rb': !core/ndarray-[^\n]+\n    source: (\d+)\n    datatype: (\w+)\n    byteorder: (\w+)\n    shape: \[(\d+), (\d+)\]',tree)
            if m is None:
                raise ValueError(f'Missing or unrecognized {key} format')
            src, kind, order, ny, nx = m.groups()
            if order != b'little':
                raise ValueError('Unsupported byte order')
            self.planes[key] = (self.offsets[int(src)], np.dtype(kind.decode()).newbyteorder('<'), int(ny), int(nx))

    def close(self):
        self.session.close()


def mapping(star,key):
    """Local L4 pixel-to-sky transform. No assumption the older WCS uses current tags."""
    loc=RR/"field"/(key+"_xy.parquet")
    if not loc.exists():
        s3=fs.S3FileSystem(anonymous=True,region="us-east-1")
        remote=f"stpubdata/roman/public/{int(key[1:6])}/L4/{key}_cat.parquet"
        table=pq.read_table(remote,columns=["x_psf","y_psf"],filesystem=s3)
        pq.write_table(table,loc)
    a=pd.read_parquet(path({"name":key}))
    xy=pd.read_parquet(loc).to_numpy()
    assert len(a)==len(xy)
    e=(a.ra_psf.to_numpy()-star.ra)*np.cos(np.deg2rad(star.dec))*3600
    n=(a.dec_psf.to_numpy()-star.dec)*3600
    d=np.hypot(e,n)
    ii=np.flatnonzero((d>1)&(d<25)&(a.psf_flags.to_numpy()==0)&np.isfinite(xy).all(axis=1))
    assert len(ii)>=20
    X=np.column_stack([np.ones(len(e)),e,n,e*e,e*n,n*n])[ii]
    test=np.arange(len(ii))%4==0
    b=np.linalg.lstsq(X[~test],xy[ii[~test]],rcond=None)[0]
    residual=np.linalg.norm(X[test]@b-xy[ii[test]],axis=1)
    assert np.quantile(residual,.95)<.05
    return b[0],np.linalg.inv(b[1:3].T),len(ii),float(np.quantile(residual,.95))


NAME="OGLE-LMC-RRLYR-12302"
SIDE=61
PLANES=["data","dq","err"]


def load(star,key):
    f=RR/"field"/(key+"_local.npz")
    if not f.exists():
        im=RomanImage(key,int(key[1:6]))
        try:
            (x,y),jac,nfit,p95=mapping(star,key)
            x0,y0=round(x)-SIDE//2,round(y)-SIDE//2
            assert 0<=x0<=4088-SIDE and 0<=y0<=4088-SIDE
            patches={p:im.patch(p,x0,y0,SIDE) for p in PLANES}
            rec=dict(key=key,nfit=nfit,p95_pix=p95,x=x-x0,y=y-y0,jac=jac.tolist(),x0=x0,y0=y0,header_sha256=im.header_hash,
                     etag=im.etag,sha256={k:sha256(v.tobytes()).hexdigest() for k,v in patches.items()})
            np.savez_compressed(f,record=json.dumps(rec),**patches)
        finally:
            im.close()
    with np.load(f) as z:
        r=json.loads(str(z["record"]))
        for k in PLANES:
            assert sha256(z[k].tobytes()).hexdigest()==r["sha256"][k]
        return r,z["data"],z["dq"]


def measure(star,key):
    rec,data,dq=load(star,key)
    t=pd.read_parquet(path({"name":key}))
    x=(t.ra_psf-star.ra)*np.cos(np.deg2rad(star.dec))*3600
    y=(t.dec_psf-star.dec)*3600
    idx=np.flatnonzero(np.hypot(x,y)<.35)
    assert len(idx)==1
    j=idx[0]
    yy,xx=np.indices(data.shape)
    radius=np.hypot(xx-rec["x"],yy-rec["y"])
    core=radius<2.5
    sky=(radius>=5)&(radius<9)&(dq==0)
    rec.update(east=float(x.iloc[j]),north=float(y.iloc[j]),flux=float(t.psf_flux.iloc[j]),
               dq_core=int((dq[core]!=0).sum()),npix=int(core.sum()),
               sum_above_sky=float(np.sum(data[core]-np.nanmedian(data[sky]))))
    return rec


if __name__=="__main__":
    (RR/"field").mkdir(exist_ok=True)
    x=pd.read_csv(HERE/"optical_parent.csv")
    i=x.index[x.ogle==NAME][0]
    data=pd.read_parquet(RR/"matched.parquet")
    keys=sorted(data.loc[data.idx==i,"key"])
    assert len(keys)==8
    with ThreadPoolExecutor(3) as pool:
        rows=list(pool.map(lambda k:measure(x.iloc[i],k),keys))
    for r in rows:
        print(r["key"],r["dq_core"],round(r["sum_above_sky"],3),round(r["flux"]),flush=True)
    (HERE/"field.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
