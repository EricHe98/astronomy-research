"""Verify actual detector coverage of public calibrated F115W frames from headers."""
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import json
import warnings

from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from astroquery.mast import MastMissions
import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from images import MAST
from inventory import CACHE,HERE,FIELD,RA,DEC,save,digest


def header(name):
    url = MAST+name
    with requests.Session() as session:
        session.mount("https://",HTTPAdapter(max_retries=Retry(total=3,backoff_factor=.5,
                                                               status_forcelist=[429,500,502,503,504])))
        raw = b""
        tag = None
        for i in range(25):
            end = 28799+2880*i
            hdr = {"Range":f"bytes={len(raw)}-{end}"}
            if tag:
                hdr["If-Match"] = tag
            with session.get(url,headers=hdr,stream=True,timeout=(15,45)) as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers["Content-Range"].startswith(f"bytes {len(raw)}-{end}/")
                tag = r.headers["ETag"]
                raw += r.content
            stream = BytesIO(raw)
            try:
                root = fits.Header.fromfile(stream)
                sci = fits.Header.fromfile(stream)
            except OSError:
                continue
            break
        else:
            raise IOError("Header too long")
    assert sci["EXTNAME"]=="SCI" and root["FILTER"]=="F115W"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",FITSFixedWarning)
        w = WCS(sci)
    nx,ny = sci["NAXIS1"],sci["NAXIS2"]
    # Linear approximation suffices to discard remote detectors.
    x,y = w.wcs_world2pix([[RA,DEC]],0)[0]
    if min(x,y,nx-1-x,ny-1-y)>-150:
        x,y = w.all_world2pix([[RA,DEC]],0)[0]
    edge = min(x,y,nx-1-x,ny-1-y)
    return dict(dataset=name,edge=round(float(edge),2),x=round(float(x),2),y=round(float(y),2),
                start=root["DATE-BEG"],header_sha256=digest(raw[:stream.tell()]),etag=tag)


def scan(dataset):
    name = dataset+"_nrc"
    hits = []
    for det in ("a1","a2","a3","a4","b1","b2","b3","b4"):
        filename = name+det+"_cal.fits"
        path = CACHE/(filename+".json")
        if not path.exists():
            save(path,header(filename))
        hits.append(json.loads(path.read_text()))
    best = max(hits,key=lambda t:t["edge"])
    print(best["dataset"],best["edge"],flush=True)
    return best


if __name__=="__main__":
    path = CACHE/"exposure.json"
    if not path.exists():
        q = MastMissions(mission="jwst").query_region(FIELD,radius=2*u.arcsec,limit=4000)
        save(path,[{k:str(z[k]) for k in q.colnames} for z in q if z["access"]=="PUBLIC"
                   and z["instrume"]=="NIRCAM" and "F115W" in z["opticalElements"]])
    ids = [r["fileSetName"] for r in json.loads(path.read_text()) if r["productLevel"]!="3"
           and r["program"] in {"1727","5893"} and r["date_obs"]<"2025-06"]
    with ThreadPoolExecutor(3) as pool:
        records = list(pool.map(scan,sorted(set(ids))))
    save(HERE/"coverage.json",records)
