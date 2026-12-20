"""Identify the DR4 row groups containing the preselected source IDs.

The public repository layout follows Gaia DR4 documentation sections 18.5.3
and 23.2.3. Only the Parquet footers are needed at this stage.
"""
from concurrent.futures import ThreadPoolExecutor
import argparse
import io
import struct
import time
from hashlib import sha256
import requests
import pyarrow.parquet as pq
from epochs import plan
from census import CACHE,get,pd,np,save,SOURCES

ROOT4="https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
FOOTERS=CACHE/"footers"
CHUNK=65536


def code(k):
    pix=int(k)>>35
    return f"{pix>>24:X}"+np.base_repr(pix%(1<<24),base=4).zfill(12)


def roster():
    raw=get("bulk-dr4-list.txt",ROOT4+"_data_file_sizes.txt").decode()
    paths=[(s.split()[0][2:],int(s.split()[-1])) for s in raw.splitlines() if s.startswith("./data/")]
    assert len(paths)==33470
    regions={q.split("/")[1][7:] for q,n in paths}
    assert len(regions)==1788
    ids=sum(list(plan(4)),[])
    by={}
    for k in ids:
        c=code(k)
        p=[c[:i] for i in range(3,8) if c[:i] in regions]
        assert len(p)==1
        by.setdefault(p[0],[]).append(int(k))
    out=[]
    for q,n in paths:
        region=q.split("/")[1][7:]
        if region in by:
            assert q.endswith(".parquet") and n>0
            out.append((q,n,np.array(by[region],dtype=np.int64)))
    return out


def request(q,n,start,end,session=None,tag=None):
    assert 0<=start<end<=n
    headers={"Range":f"bytes={start}-{end-1}"}
    if tag:
        headers["If-Match"]=tag
    client=requests if session is None else session
    for i in range(6):
        try:
            with client.get(ROOT4+q,headers=headers,stream=True,timeout=(30,180)) as r:
                r.raise_for_status()
                if r.status_code!=206 or r.headers.get("Content-Range")!=f"bytes {start}-{end-1}/{n}":
                    raise ValueError("Unexpected range or size in "+q)
                b=r.content
                if len(b)!=end-start:
                    raise IOError("Truncated response")
                actual=r.headers.get("ETag","")
                if tag and actual!=tag:
                    raise ValueError("Input changed for "+q)
                return b,actual
        except (requests.RequestException,IOError) as err:
            if i==5:
                raise
            time.sleep(2**i)


def local(q):
    return FOOTERS/(q.split("/")[-1]+".npz")


def footer(q,n):
    f=local(q)
    if not f.exists():
        raw,tag=request(q,n,max(0,n-CHUNK),n)
        assert raw[-4:]==b"PAR1"
        length=struct.unpack("<I",raw[-8:-4])[0]+8
        if length>len(raw):
            raw,tag=request(q,n,n-length,n,tag=tag)
        chunk=raw[-length:]
        temp=f.with_suffix(".part")
        with temp.open("wb") as out:
            np.savez(out,footer=np.frombuffer(chunk,dtype=np.uint8),etag=tag)
        temp.replace(f)
    with np.load(f) as z:
        chunk=z["footer"].tobytes()
        tag=str(z["etag"])
    # Prepend the standard header so this is a self-contained metadata file.
    m=pq.ParquetFile(io.BytesIO(b"PAR1"+chunk)).metadata
    return m,tag,chunk


def groups(job):
    q,n,ids=job
    m,tag,chunk=footer(q,n)
    rows=[]
    for j in range(m.num_row_groups):
        g=m.row_group(j)
        c=g.column(1)
        assert c.path_in_schema=="source_id" and c.statistics.has_min_max
        a,b=c.statistics.min,c.statistics.max
        selected=ids[(ids>=a)&(ids<=b)]
        rows.append(dict(file=q,size=n,etag=tag,footer_sha256=sha256(chunk).hexdigest(),
            group=j,rows=g.num_rows,low=str(a),high=str(b),n=len(selected),
            sources=" ".join(map(str,selected))))
    return rows


def run(workers):
    FOOTERS.mkdir(parents=True,exist_ok=True)
    entries=roster()
    print(len(entries),"files",flush=True)
    rows=[]
    start=time.monotonic()
    with ThreadPoolExecutor(workers) as pool:
        for j,part in enumerate(pool.map(groups,entries),1):
            rows.extend(part)
            if j==1 or j%50==0:
                print(j,len(entries),round(time.monotonic()-start,1),flush=True)
    x=pd.DataFrame(rows)
    assert set(" ".join(x.sources).split())==set(sum(list(plan(4)),[]))
    save(x,"bulk4_index")
    save(pd.DataFrame(SOURCES),"bulk4_manifest")
    print(len(x),x.n.gt(0).sum(),x.n.sum(),x.loc[x.n.gt(0),"file"].nunique())


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=5)
    run(p.parse_args().workers)
