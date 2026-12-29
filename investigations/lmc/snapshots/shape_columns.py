"""Two extra columns only. Exact file names, hashes and flags for the shape test."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time

import numpy as np
import pandas as pd
import pyarrow.fs as fs
import pyarrow.parquet as pq

from census import RR
from november import write
from october_catalogues import manifest

COLS=["is_extended","warning_flags"]
DIR=RR/"shape"


def get(r):
    key=r["name"]
    loc=DIR/(key+".parquet")
    url=f"stpubdata/roman/public/1006/L4/{key}_cat.parquet"
    if not loc.exists():
        for j in range(4):
            try:
                t=pq.read_table(url,columns=COLS,filesystem=s3,pre_buffer=False)
                pq.write_table(t,loc)
                break
            except OSError:
                if j==3:
                    raise
                time.sleep(2**j)
    t=pq.read_table(loc,columns=COLS)
    h=sha256()
    for k in COLS:
        h.update(t[k].to_numpy().astype("<f8").tobytes())
    return dict(key=key,sha256=h.hexdigest())


if __name__=="__main__":
    DIR.mkdir(exist_ok=True,parents=True)
    s3=fs.S3FileSystem(anonymous=True,region="us-east-1",connect_timeout=15,request_timeout=60)
    rows=sorted(manifest(["1006"]),key=lambda r:r["name"])
    checks=[]
    with ThreadPoolExecutor(6) as pool:
        for i,z in enumerate(pool.map(get,rows)):
            checks.append(z)
            if i%300==0:
                print(i+1,"of",len(rows),flush=True)
    write(pd.DataFrame(checks),"shape_reserve_hashes.csv")
    print(len(checks),"control projections")
