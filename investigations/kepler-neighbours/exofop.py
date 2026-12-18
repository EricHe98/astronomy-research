"""Index public ExoFOP files by KIC. Fetch UKIRT products only on a separate request."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import sys
import time
import pandas as pd
import requests
from census import HERE,CACHE,WREN,write

FOP="https://exofop.ipac.caltech.edu/tess/"
JDIR=CACHE/"ukirt"


def request(path,url):
    if not path.is_file():
        for attempt in range(4):
            try:
                r=requests.get(url,timeout=50)
                r.raise_for_status()
                if not r.content or (path.suffix==".fits" and not r.content.startswith(b"SIMPLE")):
                    raise ValueError("File unavailable")
                if path.suffix==".html" and b"var rowData10 = " not in r.content:
                    raise ValueError("No public file list")
                path.write_bytes(r.content)
                break
            except (ValueError,requests.RequestException):
                if attempt==3:
                    raise
                time.sleep(2**attempt)
    return path.read_bytes()


def metadata(k):
    url=FOP+"target.php?id=KIC%20"+str(k)
    try:
        raw=request(JDIR/f"{k}.html",url).decode(errors="replace")
        rows=json.JSONDecoder().raw_decode(raw.split("var rowData10 = ",1)[1])[0]
        images=[dict(kepid=k,name=r["fname"],fid=int(r["fid"]),ext=r["fext"],
               ukirt=("UKIRT" in r["fdesc"].upper() or "UKJ." in r["fname"].upper()),
               url=FOP+"get_file.php?id="+str(r["fid"])) for r in rows if r["ftype"]=="Image"]
        return images or [dict(kepid=k,error="No image files")]
    except (ValueError,requests.RequestException) as e:
        return [dict(kepid=k,error=str(e)[:80])]


def download(row):
    path=JDIR/f"{int(row.fid)}.{row.ext}"
    v=dict(kepid=row.kepid,fid=int(row.fid),ext=row.ext,url=row.url)
    try:
        raw=request(path,row.url)
        if b"<html" in raw[:300].lower():
            raise ValueError("HTML returned")
        v.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
    except (ValueError,requests.RequestException) as e:
        v.update(error=str(e)[:80])
    return v


if __name__=="__main__":
    JDIR.mkdir(exist_ok=True,parents=True)
    d=pd.read_csv(HERE/"population.csv")
    kics=sorted(set(d[(d.secure>=2)&(d.koi_disposition=="CONFIRMED")].kepid),key=lambda k:(k not in WREN,k))
    with ThreadPoolExecutor(3) as pool:
        if "--download" in sys.argv:
            t=pd.read_csv(HERE/"exofop.csv")
            u=t[t.ukirt.eq(True)&t.ext.isin(["fits","src"])]
            rows=pd.DataFrame(pool.map(download,u.itertuples()))
            write(rows,"ukirt_files")
            print(rows.groupby("ext").sha256.count())
        else:
            v=pd.DataFrame([r for group in pool.map(metadata,kics) for r in group])
            write(v,"exofop")
            print(len(kics),"targets",v[v.ukirt.eq(True)&(v.ext=="fits")].kepid.nunique(),"with UKIRT")
            print(v[v.kepid.isin(WREN)&(v.ext=="fits")][["kepid","name"]].to_string(index=False))
