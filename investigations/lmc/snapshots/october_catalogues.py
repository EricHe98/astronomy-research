"""Project five public catalogue columns for the two independent October dates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import shutil
import time

import pyarrow.fs as fs
import pyarrow.parquet as pq

from census import RR, HERE, target

PROJECT=["ra_psf","dec_psf","psf_flux","psf_flux_err","psf_flags"]
RAW=RR/"october"


def manifest(programs=("1041","1008")):
    return [dict(program=p,name=r["fileSetName"],utc=r["exposure_start_time"],detector=r["detector"])
            for p in programs for r in json.loads(target(p).read_text())
            if r["optical_element"]=="F146" and "4" in r["productLevel"]]


def path(r):
    return RAW/(r["name"]+"_cat.parquet")


def load(r):
    f=path(r)
    key=f'stpubdata/roman/public/{r["program"]}/L4/{f.name}'
    if not f.exists():
        for j in range(4):
            try:
                tab=pq.read_table(key,filesystem=s3,columns=PROJECT,pre_buffer=False,use_threads=True)
                pq.write_table(tab,f.with_suffix(".part"))
                f.with_suffix(".part").replace(f)
                break
            except OSError:
                if j==3:
                    raise
                time.sleep(2**j)
    data=pq.read_table(f,columns=PROJECT)
    digest=sha256()
    for name in PROJECT:
        digest.update(data[name].to_numpy().astype("<f8").tobytes())
    return dict(**r,rows=len(data),sha256=digest.hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--reserve",action="store_true")
    args=p.parse_args()
    RAW.mkdir(exist_ok=True,parents=True)
    rows=sorted(manifest(["1006"]) if args.reserve else manifest(),key=lambda r:r["name"])
    assert len(rows)==len({r["name"] for r in rows})==(1674 if args.reserve else 432)
    assert shutil.disk_usage(RAW).free>4*1024**3
    s3=fs.S3FileSystem(anonymous=True,region="us-east-1",connect_timeout=15,request_timeout=60)
    ledger=[]
    with ThreadPoolExecutor(args.workers) as pool:
        for i,item in enumerate(pool.map(load,rows)):
            ledger.append(item)
            if i%40==0:
                print(i+1,"of",len(rows),flush=True)
    f=HERE/("reserve_catalogues.json" if args.reserve else "october_catalogues.json")
    if f.exists():
        assert json.loads(f.read_text())==ledger
    else:
        f.write_text(json.dumps(ledger,indent=2)+"\n")
    print(len(ledger),"catalogues",sum(v["rows"] for v in ledger),"rows")
