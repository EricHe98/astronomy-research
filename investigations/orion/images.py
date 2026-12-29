"""Extract small, versioned Webb and Roman images of the HH 207 field."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import io
import json
import sys

import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from astropy.io import fits
from astropy.wcs import WCS

from inventory import CACHE,HERE,RA,DEC,save,digest
sys.path.insert(0,str(HERE.parents[1]/"scripts"))
from roman_cutout import RomanImage

MAST = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/"
WEBB = {"F162M":"f150w2-f162m","F212N":"clear-f212n"}


def polynomial(e,n):
    e,n = np.broadcast_arrays(np.asarray(e)/40.,np.asarray(n)/40.)
    return np.stack([e**i*n**(d-i) for d in range(4) for i in range(d+1)],axis=-1)


def native(record,e,n):
    return polynomial(e,n)@np.asarray(record["coefficients"])


def mapping(transform,side):
    # Fit a cubic map on the sky. Check a disjoint, interleaved set of points.
    def sample(grid):
        e,n = np.meshgrid(grid,grid)
        e,n = e.ravel(),n.ravel()
        x,y = transform(RA+e/(3600*np.cos(np.deg2rad(DEC))),DEC+n/3600)
        return polynomial(e,n),np.column_stack([x,y])
    a,z = sample(np.linspace(-41,41,13))
    b,test = sample(np.linspace(-41,41,13)[:-1]+41/12)
    origin = np.rint(z[len(z)//2]).astype(int)-side//2
    coef = np.linalg.lstsq(a,z-origin,rcond=None)[0]
    err = np.linalg.norm(b@coef+origin-test,axis=1).max()
    if not np.isfinite(err) or err>.005:
        raise ValueError(f"Sky projection error {err}")
    return dict(origin=origin.tolist(),side=side,coefficients=coef.tolist(),max_error_pixels=err)


def download_webb(band):
    name = f"jw01256-o001_t001_nircam_{WEBB[band]}_i2d.fits"
    url = MAST+name
    session = requests.Session()
    session.mount("https://",HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
    tag = None
    total = 0
    def read(start,n):
        nonlocal tag,total
        headers = {"Range":f"bytes={start}-{start+n-1}"}
        if tag:
            headers["If-Match"] = tag
        with session.get(url,headers=headers,stream=True,timeout=(15,100)) as r:
            r.raise_for_status()
            if r.status_code!=206 or not r.headers["Content-Range"].startswith(f"bytes {start}-{start+n-1}/"):
                raise IOError("Archive did not honor requested byte range")
            if tag is not None and r.headers["ETag"]!=tag:
                raise IOError("Mosaic changed")
            tag = r.headers["ETag"]
            payload = r.content
        if len(payload)!=n:
            raise IOError("Short response")
        total += n
        return payload
    try:
        head = read(0,57600)
        file = io.BytesIO(head)
        root = fits.Header.fromfile(file)
        sci = fits.Header.fromfile(file)
        start = file.tell()
        assert sci["EXTNAME"]=="SCI" and sci["BITPIX"]==-32 and sci["BUNIT"]=="MJy/sr"
        assert sci.get("BSCALE",1)==1 and sci.get("BZERO",0)==0
        nx,ny = sci["NAXIS1"],sci["NAXIS2"]
        side = 3491
        wcs = WCS(sci)
        meta = mapping(wcs.world_to_pixel_values,side)
        x,y = meta["origin"]
        assert x>=0 and y>=0 and x+side<=nx and y+side<=ny
        d = np.empty((side,side),dtype="<f4")
        for j in range(0,side,240):
            rows = min(side-j,240)
            raw = read(start+4*(y+j)*nx,4*rows*nx)
            d[j:j+rows] = np.frombuffer(raw,dtype=">f4").reshape(rows,nx)[:,x:x+side]
        meta.update(dataset=name,band=band,url=url,etag=tag,header_sha256=digest(head[:start]),
                    start=root["DATE-BEG"],end=root["DATE-END"],version=root["CAL_VER"],transfer=total)
        return meta,dict(data=d)
    finally:
        session.close()


def download_roman(band,detector):
    rows = json.loads((HERE/"inventory.json").read_text())["roman"]
    item, = [r for r in rows if r["detector"]==detector and r["filter"]==band]
    image = RomanImage(item["dataset"],1083)
    try:
        wcs = image.meta["wcs"]
        side = 801
        meta = mapping(lambda a,b:wcs.invert(a,b,with_bounding_box=False),side)
        planes = {key:image.patch(key,*meta["origin"],side) for key in ("data","dq","err")}
        meta.update(dataset=item["dataset"],band=band,url=image.url,etag=image.etag,header_sha256=image.header_hash,
                    start=item["start"],version=image.version,transfer=image.transferred)
        return meta,planes
    finally:
        image.close()


def fetch(task):
    band,detector = task
    path = CACHE/(detector+"_"+band+".npz")
    if path.exists():
        with np.load(path) as f:
            meta = json.loads(str(f["meta"]))
    else:
        meta,planes = download_webb(band) if detector=="NIRCAM" else download_roman(band,detector)
        meta["detector"] = detector
        meta["sha256"] = {k:digest(a.tobytes()) for k,a in planes.items()}
        np.savez_compressed(path,meta=json.dumps(meta),**planes)
    with np.load(path) as f:
        for k,h in meta["sha256"].items():
            if digest(f[k].tobytes())!=h:
                raise IOError("Cached plane checksum failed")
    print(meta["dataset"],meta["origin"],meta["max_error_pixels"],meta["transfer"],flush=True)
    return meta


def load(band,detector):
    file = "webb" if detector=="NIRCAM" else detector.lower()
    if band=="F146":
        file = "wide"
    records = json.loads((HERE/(file+".json")).read_text())
    record, = [r for r in records if r["band"]==band and r["detector"]==detector]
    with np.load(CACHE/(detector+"_"+band+".npz")) as f:
        planes = {k:f[k] for k in record["sha256"]}
    if any(digest(a.tobytes())!=record["sha256"][k] for k,a in planes.items()):
        raise IOError("Cutout differs from released digest")
    return record,planes


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("group",choices=["webb","wfi18","wfi16","wide"])
    group = p.parse_args().group
    tasks = [(b,"NIRCAM") for b in WEBB] if group=="webb" else [(b,group.upper()) for b in ("F158","F213")]
    if group=="wide":
        tasks = [("F146",d) for d in ("WFI18","WFI16")]
    with ThreadPoolExecutor(2) as pool:
        records = list(pool.map(fetch,tasks))
    save(HERE/(group+".json"),records)
