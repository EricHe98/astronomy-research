"""Cache the control stars only by default. The target needs a separate calibration decision."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from hashlib import sha256
import json
import sys
import time
import numpy as np
import pandas as pd

from preflight import HERE,CACHE,STAR,save
sys.path.insert(0,str(HERE.parents[1]/"scripts"))
from roman_cutout import RomanImage

DIR=CACHE/"stamps"


def stars(band):
    t=pd.read_csv(HERE/"comparisons.csv",dtype={"Source":str})
    dist={"F213":"dk","F184":"dh","F158":"dh"}[band]
    return t[t.eligible&(t[dist]<=.5)].sort_values("Source"),t[t.target]


def get_frame(row,t,tag):
    key=row.fileSetName
    file=DIR/(key+"_"+tag+".npz")
    if file.exists():
        with np.load(file) as f:
            entry=json.loads(str(f["entry"]))
            assert entry["stars"]==t.Source.to_list()
            for name in ("data","dq"):
                assert sha256(f[name].tobytes()).hexdigest()==entry[name+"_sha"]
            return entry
    im=RomanImage(key,1043)
    # Reuse LZ4 block headers across stars in the same exposure.
    im.read=lru_cache(maxsize=320)(im.read)
    try:
        x,y=im.meta["wcs"].invert(t.ra26.values,t.dec26.values,with_bounding_box=False)
        x0,y0=np.rint(x).astype(int)-26,np.rint(y).astype(int)-26
        planes={k:np.stack([im.patch(k,int(i),int(j),53) for i,j in zip(x0,y0)]) for k in ("data","dq")}
        item=dict(file=key,block=int(row.block),tag=tag,url=im.url,etag=im.etag,version=im.version,
            header_sha=im.header_hash,stars=t.Source.to_list(),x0=x0.tolist(),y0=y0.tolist(),
            x=(x-x0).tolist(),y=(y-y0).tolist(),transferred=im.transferred,
            **{k+"_sha":sha256(a.tobytes()).hexdigest() for k,a in planes.items()})
        tmp=file.with_suffix(".tmp.npz")
        np.savez_compressed(tmp,entry=json.dumps(item),**planes)
        tmp.replace(file)
        return item
    finally:
        im.read.cache_clear()
        im.close()


def process(band,tag):
    controls,target=stars(band)
    if tag=="target":
        result=json.loads((HERE/"F213_calibration.json").read_text())
        if not result["pass"]:
            raise ValueError("Predeclared F213 calibration failed")
        if band=="F158":
            mask_check=json.loads((HERE/"mask_advance.json").read_text())
            if not mask_check["pass"]:
                raise ValueError("F158 preflight failed")
    elif tag!="controls":
        raise ValueError(tag)
    t=controls if tag=="controls" else target
    DIR.mkdir(parents=True,exist_ok=True)
    dates=pd.read_csv(HERE/"windows.csv")
    dates=dates[dates.optical_element==band]

    def worker(row):
        for j in range(3):
            try:
                return get_frame(row,t,tag)
            except Exception as e:
                if j==2:
                    return dict(file=row.fileSetName,error=str(e)[:160])
                time.sleep(2**j)

    print(band,tag,len(t),"stars",len(dates),"frames",flush=True)
    with ThreadPoolExecutor(5) as pool:
        output=[]
        for i,r in enumerate(pool.map(worker,dates.itertuples()),1):
            output.append(r)
            if i in (1,5,10,20,30,36):
                print(i,r.get("error",r.get("transferred")),flush=True)
    (HERE/(band+"_"+tag+"_files.json")).write_text(json.dumps(output,indent=1)+"\n")
    if any("error" in row for row in output):
        raise SystemExit("Some requests failed")


if __name__=="__main__":
    process(sys.argv[1] if len(sys.argv)>1 else "F213",sys.argv[2] if len(sys.argv)>2 else "controls")
