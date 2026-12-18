"""Index NASA's public DR25 positional probability reports without extracting archive paths."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import io
import json
import re
import tarfile
import time

import pandas as pd
import numpy as np
from pypdf import PdfReader
import requests

from census import CACHE,HERE,write

URL="https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/docs/appPdfReports_20170420.tar"
SIZE=1019637760
CHUNK=12*1024*1024
DEST=CACHE/"app"
ARCHIVE=DEST/"reports.tar"


def part(start):
    stop=min(SIZE,start+CHUNK)
    f=DEST/f"segment-{start}"
    if f.is_file() and f.stat().st_size==stop-start:
        return f
    for attempt in range(4):
        try:
            r=requests.get(URL,headers={"Range":f"bytes={start}-{stop-1}"},timeout=160)
            r.raise_for_status()
            assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {start}-{stop-1}/{SIZE}"
            assert len(r.content)==stop-start
            f.write_bytes(r.content)
            return f
        except requests.RequestException:
            if attempt==3:
                raise
            time.sleep(2**attempt)


def fetch():
    DEST.mkdir(exist_ok=True,parents=True)
    if ARCHIVE.is_file() and ARCHIVE.stat().st_size==SIZE:
        return
    with ThreadPoolExecutor(4) as pool:
        files=list(pool.map(part,range(0,SIZE,CHUNK)))
    with ARCHIVE.open("wb") as stream:
        for f in files:
            stream.write(f.read_bytes())
    assert ARCHIVE.stat().st_size==SIZE


def index():
    fetch()
    group=pd.read_csv(HERE/"population.csv")
    p=group[group.koi_disposition=="CONFIRMED"].drop_duplicates("kepoi_name")
    selected={f'kplr{int(v.kepid):09d}_{v.kepoi_name.replace(".","_")}_dr25_app.pdf':v for v in p.itertuples()}
    assert len(selected)==len(p)
    files=[]
    probabilities=[]
    with tarfile.open(ARCHIVE,mode="r:") as archive:
        members={m.name:m for m in archive if m.isfile()}
        for name,r in selected.items():
            item=dict(kepid=r.kepid,kepoi_name=r.kepoi_name,planet=r.kepler_name,member=name,found=name in members)
            files.append(item)
            if name not in members:
                continue
            m=members[name]
            data=archive.extractfile(m).read()
            assert len(data)==m.size and data.startswith(b"%PDF")
            item.update(offset=m.offset_data,size=m.size,sha256=sha256(data).hexdigest())
            file=DEST/name
            file.write_bytes(data)
            text=" ".join(PdfReader(io.BytesIO(data)).pages[0].extract_text().split())
            file.with_suffix(".txt").write_text(text,encoding="utf8")
            tab=text.split("Mean Modeled Depth",1)[1].split("Table 1:",1)[0].strip()
            lines=re.split(r"(?=(?<![a-zA-Z])(?:KIC |hiresKIC |UKIRT |background ))",tab)
            for l in lines:
                v=l.split()
                if not v:
                    continue
                if v[0]=="background":
                    v.insert(1,"-")
                if len(v)!=7 or v[4]!="±":
                    raise ValueError((name,l))
                probabilities.append(dict(kepoi_name=r.kepoi_name,planet=r.kepler_name,label=v[0],id=v[1],
                    kp=v[2],relative_probability=float(v[3]),printed_error=float(v[5]),depth=v[6],
                    target=int(v[0]=="KIC" and v[1]==str(r.kepid))))
    probs=pd.DataFrame(probabilities)
    assert probs[probs.label=="background"].kepoi_name.nunique()==sum(v["found"] for v in files)
    assert np.max(abs(probs.groupby("kepoi_name").relative_probability.sum()-1))<.002
    write(probs,"app_prior")
    write(pd.DataFrame(files),"app_files")
    print("Archive",len(members),"members, reports",sum(v["found"] for v in files),"of",len(files))


if __name__=="__main__":
    index()
