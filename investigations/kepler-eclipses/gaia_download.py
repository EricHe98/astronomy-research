"""ESA Gaia DataLink. Fetch all DR4 FoV transits, including rejected measurements."""
from hashlib import sha256
import io
import time
import pandas as pd
import requests
from basics import C,read,save

DATA="https://gea.esac.esa.int/data-server/data"
GDIR=C/"dr4-photometry"


def payload(ids):
    return dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",ID=",".join(map(str,ids)),RELEASE="Gaia DR4",
                DATA_STRUCTURE="DATAMODEL_GAIA",FORMAT="csv",VALID_DATA="false")


def one(part):
    ids=part.source_id.astype(str).to_list()
    file=GDIR/(ids[0]+"-"+ids[-1]+".csv")
    if not file.exists():
        for j in range(3):
            try:
                r=requests.post(DATA,data=payload(ids),timeout=(20,540))
                r.raise_for_status()
                if not r.content.startswith(b"solution_id,source_id,transit_id,"):
                    raise ValueError("unexpected DataLink format")
                file.write_bytes(r.content)
                break
            except (requests.RequestException,ValueError):
                if j==2:
                    raise
                time.sleep(6*(j+1))
    raw=file.read_bytes()
    d=pd.read_csv(io.BytesIO(raw),dtype={"source_id":str,"transit_id":str,"solution_id":str})
    assert set(d.source_id)==set(ids)
    digest=sha256(b"\n".join(sorted(raw.splitlines()))).hexdigest()
    return d.sort_values(["source_id","transit_id"]),file.name,digest


def data():
    GDIR.mkdir(parents=True,exist_ok=True)
    table=read("gaia_inventory").sort_values("KIC")
    out=[]
    parts=[]
    # Small batches avoid long DataLink read timeouts. Split the last seven 3 + 4.
    assert len(table)==91
    edges=[*range(0,85,4),87,91]
    for start,stop in zip(edges,edges[1:]):
        t=table.iloc[start:stop]
        d,name,digest=one(t)
        parts.append(d)
        for a in t.itertuples():
            out.append(dict(KIC=a.KIC,dr4=str(a.source_id),batch=name,sha256=digest,n=sum(d.source_id==str(a.source_id))))
    save(pd.DataFrame(out),"gaia_files")
    return pd.concat(parts,ignore_index=True)


if __name__=="__main__":
    v=data()
    print(v.source_id.nunique(),len(v),v.columns.to_list())
    print("Batches",read("gaia_files").batch.nunique())
