"""Recover independent F146 postage stamps, quality masks and local sky scales."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import json
import hashlib
import numpy as np

from neighbors import targets
from footprints import CACHE, HERE, OUT, save

sys.path.insert(0,str(HERE.parents[1]/"scripts"))
from roman_cutout import RomanImage

STAMPS = CACHE/"roman"
KOIS = (284,1359,298,2093,1781,1050)


def fetch(task):
    koi,ra,dec,key = task
    path = STAMPS/(key+".npz")
    if path.exists():
        with np.load(path) as f:
            entry = json.loads(str(f["entry"]))
            if entry["koi"]!=koi:
                raise ValueError("Two targets in this exposure. Give each a distinct cache name")
            return entry
    image = RomanImage(key,1087)
    try:
        wcs = image.meta["wcs"]
        x,y = wcs.invert(ra,dec,with_bounding_box=False)
        x0,y0 = int(round(x))-72,int(round(y))-72
        _,_,h,w = image.planes["data"]
        if not (0<=x<w and 0<=y<h):
            raise ValueError(f"{key} outside image")
        x0,y0 = min(max(x0,0),w-145),min(max(y0,0),h-145)
        # Convert detector displacements [column, row] to [east, north] in arcsec.
        rr,dd = wcs(np.array([x,x+1,x]),np.array([y,y,y+1]))
        jac = np.array([(rr[1:]-rr[0])*np.cos(np.deg2rad(dec)),dd[1:]-dd[0]])*3600
        planes = {name:image.patch(name,x0,y0,145) for name in ("data","dq","err")}
        entry = dict(koi=koi,dataset=key,url=image.url,etag=image.etag,version=image.version,
                     header_sha256=image.header_hash,utc=str(image.meta["exposure"]["start_time"]),
                     xy_origin=[x0,y0],nominal=[float(x-x0),float(y-y0)],jac=jac.tolist(),
                     shape=[145,145],sha256={k:hashlib.sha256(v.tobytes()).hexdigest() for k,v in planes.items()})
        np.savez_compressed(path,entry=json.dumps(entry),**planes)
        return entry
    finally:
        image.close()


def main():
    STAMPS.mkdir(parents=True,exist_ok=True)
    tasks = []
    systems = targets()
    for koi in KOIS:
        s = systems[koi]
        a = s["signals"][0]
        tasks.extend((koi,float(a["ra"]),float(a["dec"]),f["dataset"]) for f in s["frames"])
    with ThreadPoolExecutor(3) as pool:
        rows = []
        for record in pool.map(fetch,tasks):
            rows.append(record)
            print(record["koi"],record["dataset"],record["utc"],flush=True)
    save(OUT/"roman.json",rows)


if __name__=="__main__":
    main()
