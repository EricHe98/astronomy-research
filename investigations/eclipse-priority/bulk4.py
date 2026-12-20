"""Extract only G-band and quality columns for the locked DR4 sample.

Use the archive's row-group index. Retain even partial sources on file or
row-group boundaries. Save the row masks' results, not whole sky sectors.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import io
import json
import time
import requests
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from census import CACHE,HERE,pd,np,save
from epochs import FIELDS,plan
from bulk4_index import request,footer

OUT=CACHE/"bulk4"


class Windows(io.RawIOBase):
    """A seekable view of just the downloaded column chunks, at original offsets."""
    def __init__(self,size,ranges):
        self.pos=0
        self.size=size
        self.ranges=ranges

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self,offset,whence=0):
        self.pos=[0,self.pos,self.size][whence]+offset
        return self.pos

    def read(self,n=-1):
        if n<0:
            n=self.size-self.pos
        p=self.pos
        if not n or p==self.size:
            return b""
        for a,b,data in self.ranges:
            if a<=p and p+n<=b:
                self.pos+=n
                return data[p-a:p-a+n]
        raise IOError(f"unrequested bytes {p} to {p+n}")


def entries():
    d=pd.read_csv(HERE/"bulk4_index.csv",dtype={"sources":str,"low":str,"high":str},keep_default_na=False)
    return list(d[d.n.gt(0)].itertuples(index=False))


def locate(a):
    return OUT/(a.file.split("/")[-1][:-8]+f"_{a.group}.csv")


def offsets(c):
    start=c.dictionary_page_offset if c.has_dictionary_page else c.data_page_offset
    return start,start+c.total_compressed_size


def decode(a,m,buffers):
    ids=pa.array([int(k) for k in a.sources.split()],type=pa.int64())
    wanted={}
    with pq.ParquetFile(Windows(a.size,buffers),metadata=m,pre_buffer=False) as pf:
        for k in FIELDS[4]:
            col=pf.read_row_group(a.group,columns=[k],use_threads=False).column(k)
            if k=="source_id":
                assert col.type==pa.int64() and len(col)==a.rows
                take=pc.indices_nonzero(pc.is_in(col,value_set=ids))
                assert len(take)>0
            values=pc.take(col,take).to_pylist()
            if k in ("source_id","transit_id"):
                assert col.type==pa.int64() and None not in values
                values=list(map(str,values))
            if k=="phot_ccd_proc_flags":
                values=[str(tuple(v)) if v is not None else "" for v in values]
            wanted[k]=values
            del col
    d=pd.DataFrame(wanted)
    assert set(d.source_id)==set(a.sources.split())
    assert not d.duplicated(["source_id","transit_id"]).any()
    return d


def acquire(a):
    f=locate(a)
    meta=f.with_suffix(".json")
    if meta.exists() and f.exists():
        rec=json.loads(meta.read_text())
        if (rec["footer_sha256"]==a.footer_sha256 and rec["sources"]==a.sources
                and sha256(f.read_bytes()).hexdigest()==rec["sha256"]):
            return rec
    m,tag,chunk=footer(a.file,a.size)
    assert tag==a.etag and sha256(chunk).hexdigest()==a.footer_sha256
    g=m.row_group(a.group)
    rec=dict(file=a.file,group=a.group,footer_sha256=a.footer_sha256,sources=a.sources)
    buffers=[]
    with requests.Session() as session:
        for name,lo,hi in [("g",1,8),("flags",20,21)]:
            start=offsets(g.column(lo))[0]
            stop=offsets(g.column(hi))[1]
            data,_=request(a.file,a.size,start,stop,session,tag)
            rec[name+"_from"]=start
            rec[name+"_stop"]=stop
            rec[name+"_sha256"]=sha256(data).hexdigest()
            buffers.append((start,stop,data))
    d=decode(a,m,buffers)
    rec["rows"]=len(d)
    content=d.to_csv(index=False,lineterminator="\n",float_format="%.17g").encode()
    rec["sha256"]=sha256(content).hexdigest()
    tmp=f.with_suffix(".part")
    tmp.write_bytes(content)
    tmp.replace(f)
    tmp.write_text(json.dumps(rec))
    tmp.replace(meta)
    return rec


def run(workers,limit):
    OUT.mkdir(parents=True,exist_ok=True)
    jobs=entries()
    if limit:
        jobs=jobs[:limit]
    t=time.monotonic()
    rows=[]
    with ThreadPoolExecutor(workers) as pool:
        for j,rec in enumerate(pool.map(acquire,jobs),1):
            rows.append(rec)
            if j==1 or j%50==0 or j==len(jobs):
                print(j,len(jobs),sum(q["rows"] for q in rows),round(time.monotonic()-t,1),flush=True)
    if not limit:
        v=pd.DataFrame(rows)
        assert set(" ".join(v.sources).split())==set(sum(list(plan(4)),[]))
        save(v,"bulk4_files")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=3)
    p.add_argument("--limit",type=int,default=0)
    a=p.parse_args()
    run(a.workers,a.limit)
