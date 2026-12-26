"""ESA DataLink crowding estimates. These are flags and predictions, not flux corrections."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from time import sleep
import io
import pandas as pd
import requests
from basics import read,save,C
from gaia_download import payload,DATA

CDIR=C/"dr4-crowding"


def fetch(t):
    ids=t.source_id.astype(str).to_list()
    q=payload(ids)
    q["RETRIEVAL_TYPE"]="EPOCH_SPECTRUM_XP_CROWDING"
    path=CDIR/(ids[0]+"-"+ids[-1]+".csv")
    if not path.exists():
        for j in range(3):
            try:
                r=requests.post(DATA,data=q,timeout=(25,310))
                r.raise_for_status()
                if not r.content.startswith(b"solution_id,source_id,transit_id,"):
                    raise ValueError("unexpected DataLink response")
                path.write_bytes(r.content)
                break
            except (requests.RequestException,ValueError):
                if j==2:
                    raise
                sleep(8*(j+1))
    raw=path.read_bytes()
    digest=sha256(b"\n".join(sorted(raw.splitlines()))).hexdigest()
    d=pd.read_csv(io.BytesIO(raw),dtype={"source_id":str,"transit_id":str})
    assert set(d.source_id)<=set(ids)
    rows=[dict(KIC=a.KIC,dr4=str(a.source_id),batch=path.name,sha256=digest,
               n=sum(d.source_id==str(a.source_id))) for a in t.itertuples()]
    return d,rows


def crowding():
    CDIR.mkdir(exist_ok=True,parents=True)
    table=read("gaia_inventory").sort_values("KIC")
    edges=[*range(0,85,4),87,91]
    parts=[table.iloc[i:j] for i,j in zip(edges,edges[1:])]
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=list(pool.map(fetch,parts))
    rows=[r for _,batch in results for r in batch]
    d=pd.concat([z for z,_ in results],ignore_index=True)
    assert not d.duplicated(["source_id","transit_id"]).any()
    save(pd.DataFrame(rows),"gaia_crowd_files")
    return d


if __name__=="__main__":
    d=crowding()
    print(len(d),d.source_id.nunique())
