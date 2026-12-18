"""Acquire only predeclared control stamps. No target code path is present."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
from places import CACHE, HERE, ROOT, SIDE, build, dump

sys.path.insert(0,str(ROOT/"scripts"))
from roman_cutout import RomanImage

DEST = CACHE/"control_fields"
PLAN = json.loads((HERE/"fields.json").read_text())
SKY = {p["key"]:p["sky"] for p in PLAN["fields"]}
PLANES = ("data","dq","err")


def destination(job):
    return DEST / (job["field"]+"_"+job["dataset"]+".npz")


def check_job(job,record,planes):
    assert all(record[k]==v for k,v in job.items())
    assert record["sky"]==SKY[job["field"]]
    assert all(plane.shape==(SIDE,SIDE) for plane in planes)
    for key,plane in zip(PLANES,planes,strict=True):
        if hashlib.sha256(plane.tobytes()).hexdigest()!=record["sha256"][key]:
            raise ValueError("pixel checksum mismatch")


def cached(job):
    with np.load(destination(job),allow_pickle=False) as f:
        record = json.loads(str(f["record"]))
        planes = tuple(f[k] for k in PLANES)
    check_job(job,record,planes)
    return record,planes


def read_patch(job,img):
    start = img.transferred
    ra,dec = SKY[job["field"]]
    wcs = img.meta["wcs"]
    x,y = map(float,wcs.invert(ra,dec,with_bounding_box=False))
    x0,y0 = round(x)-SIDE//2,round(y)-SIDE//2
    r,d = wcs(np.array([x,x+1,x]),np.array([y,y,y+1]))
    jac = 3600*np.array([(r[1:]-r[0])*np.cos(np.deg2rad(dec)),d[1:]-d[0]])
    assert np.hypot((r[0]-ra)*np.cos(np.deg2rad(dec)),d[0]-dec)*3600<.01
    assert np.max(np.linalg.svd(jac,compute_uv=False))*SIDE/np.sqrt(2)<18
    assert 0<=x0<=4088-SIDE and 0<=y0<=4088-SIDE
    # A compressed row may span other sky positions. Only the requested
    # control rectangle survives the range reader.
    stamps = {key:img.patch(key,x0,y0,SIDE) for key in PLANES}
    exp=img.meta["exposure"]
    record=dict(**job,sky=[ra,dec],xy=[x-x0,y-y0],origin=[x0,y0],jac=jac.tolist(),
                version=img.version,etag=img.etag,header_sha256=img.header_hash,
                utc=str(exp["start_time"]),plane_bytes=img.transferred-start,
                sha256={k:hashlib.sha256(v.tobytes()).hexdigest() for k,v in stamps.items()})
    check_job(job,record,stamps.values())
    path=destination(job)
    tmp=path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp,record=json.dumps(record),**stamps)
    os.replace(tmp,path)
    return record


def group(items,fetch):
    for attempt in range(3):
        img=None
        try:
            batch=[]
            for job in items:
                if destination(job).exists():
                    rec,_=cached(job)
                elif fetch:
                    if img is None:
                        img=RomanImage(job["dataset"],1018)
                    rec=read_patch(job,img)
                else:
                    raise FileNotFoundError(destination(job))
                batch.append(rec)
            assert len({r["version"] for r in batch})==1
            return batch
        except Exception as exc:
            if not fetch or attempt==2 or isinstance(exc,(ValueError,AssertionError)):
                raise
            time.sleep(2**(attempt+1))
        finally:
            if img is not None:
                img.close()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--fetch",action="store_true")
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--field",choices=SKY)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    plan,jobs=build()
    assert plan==PLAN
    DEST.mkdir(exist_ok=True,parents=True)
    groups=defaultdict(list)
    for item in jobs:
        if not args.field or item["field"]==args.field:
            groups[item["dataset"]].append(item)
    result=[]
    failures=[]
    start=time.monotonic()
    with ThreadPoolExecutor(args.workers) as pool:
        futures={pool.submit(group,items,args.fetch):name for name,items in groups.items()}
        for i,future in enumerate(as_completed(futures),1):
            try:
                result.extend(future.result())
            except Exception as exc:
                failures.append((futures[future],repr(exc)))
                print("FAILED",failures[-1],flush=True)
                if i<=8 and len(failures)>=4:
                    for f in futures:
                        f.cancel()
                    raise
            if i==1 or i%10==0 or i==len(groups):
                print(i,len(groups),"files",len(result),"stamps",round(time.monotonic()-start,1),"seconds",flush=True)
    if failures:
        raise RuntimeError(f"Missing {len(failures)} products. Resume with --fetch")
    if not args.field:
        assert len(result)==480
        result.sort(key=lambda r:(r["field"],r["index"]))
        if args.check:
            assert result==json.loads((HERE/"control_inputs.json").read_text())
        else:
            dump("control_inputs.json",result)
    print("Plane reads (GB)",sum(r["plane_bytes"] for r in result)/1.e9)


if __name__=="__main__":
    main()
