"""Select Gaia DR3 transit vectors from the original ESA bulk CSV distribution."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import re
import time
import requests
from census import CACHE,SOURCES,get,save,pd,np
from epochs import plan,FIELDS

ROOT3="https://cdn.gea.esac.esa.int/Gaia/gdr3/Photometry/epoch_photometry/"
OUT=CACHE/"bulk3"
csv.field_size_limit(10_000_000)


def entries():
    raw=get("bulk-dr3-list.txt",ROOT3+"_MD5SUM.txt").decode()
    ids=sum(list(plan(3)),[])
    cells=np.array([int(k)>>43 for k in ids])
    jobs=[]
    for line in raw.splitlines():
        check,file=line.split()
        low,high=map(int,re.fullmatch(r"EpochPhotometry_(\d+)-(\d+)\.csv\.gz",file).groups())
        use=np.flatnonzero((cells>=low)&(cells<=high))
        if len(use):
            jobs.append((file,check,[ids[i] for i in use]))
    assert sorted(k for _,_,part in jobs for k in part)==ids
    return jobs


def fetch(file,check):
    f=OUT/file
    for j in range(6):
        try:
            if j==0 and f.exists():
                tmp=f
            else:
                tmp=f.with_suffix(".part")
                with requests.get(ROOT3+file,timeout=(25,180),stream=True) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as dest:
                        for b in r.iter_content(1024*256):
                            dest.write(b)
            data=tmp.read_bytes()
            if hashlib.md5(data,usedforsecurity=False).hexdigest()!=check:
                raise IOError("ESA checksum mismatch for "+file)
            if tmp!=f:
                tmp.replace(f)
            return f,len(data),hashlib.sha256(data).hexdigest()
        except (requests.RequestException,IOError):
            if j==5:
                raise
            time.sleep(2**j)


def flag(v):
    a=json.loads(v)
    assert set(a)<={"True","False"}
    return np.array(a)=="True"


def select(f,ids):
    wanted={k.encode() for k in ids}
    rows=[]
    with gzip.open(f,"rb") as z:
        header=next(l for l in z if not l.startswith(b"#")).decode().strip().split(",")
        assert header[1]=="source_id"
        for line in z:
            if line.split(b",",2)[1] not in wanted:
                continue
            a=dict(zip(header,next(csv.reader([line.decode()])),strict=True))
            v={k:json.loads(a[k]) for k in FIELDS[3] if k.startswith("g_transit_")}
            v["transit_id"]=[str(i) for i in json.loads(a["transit_id"])]
            v["variability_flag_g_reject"]=flag(a["variability_flag_g_reject"])
            v["n_ccd"]=json.loads(a["g_transit_n_obs"])
            v["af_reject"]=sum(flag(a[f"photometry_flag_af{i}_reject"]) for i in range(1,10))
            q=pd.DataFrame(v)
            assert len(q)==int(a["n_transits"]) and q.transit_id.is_unique
            q.insert(0,"source_id",a["source_id"])
            rows.append(q)
    t=pd.concat(rows,ignore_index=True)
    assert set(t.source_id)==set(ids) and len(rows)==len(ids)
    return t


def acquire(job):
    file,check,ids=job
    f,size,h=fetch(file,check)
    t=select(f,ids)
    rec=dict(file=file,size=size,md5=check,sha256=h,sources=" ".join(ids),rows=len(t))
    return t,rec


def run(workers,limit):
    OUT.mkdir(parents=True,exist_ok=True)
    jobs=entries()
    if limit:
        jobs=jobs[:limit]
    start=time.monotonic()
    parts=[]
    rows=[]
    with ThreadPoolExecutor(workers) as pool:
        for j,(t,rec) in enumerate(pool.map(acquire,jobs),1):
            parts.append(t)
            rows.append(rec)
            if j==1 or j%10==0 or j==len(jobs):
                print(j,len(jobs),sum(q["rows"] for q in rows),round(time.monotonic()-start,1),flush=True)
    if not limit:
        d=pd.concat(parts,ignore_index=True)
        assert d.source_id.nunique()==5547 and not d.duplicated(["source_id","transit_id"]).any()
        d.to_parquet(CACHE/"dr3.parquet",index=False)
        save(pd.DataFrame(rows),"bulk3_files")
        save(pd.DataFrame(SOURCES),"bulk3_manifest")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--limit",type=int,default=0)
    args=p.parse_args()
    run(args.workers,args.limit)
