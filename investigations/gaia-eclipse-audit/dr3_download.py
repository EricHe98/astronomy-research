"""Download complete DR3 DataLink epoch tables for processing diagnostics."""
from hashlib import sha256
import io
import time
import requests
import zipfile
from gaia_download import DATA
from catalogues import CACHE,pd,read,save

ROOT=CACHE/"dr3-photometry"


def batch(ids):
    ROOT.mkdir(exist_ok=True,parents=True)
    key=ROOT/(ids[0]+"-"+ids[-1]+".zip")
    if not key.exists():
        params=dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",ID=",".join(ids),RELEASE="Gaia DR3",
                    DATA_STRUCTURE="DATAMODEL_STANDARD",FORMAT="csv",VALID_DATA="false")
        for i in range(5):
            try:
                r=requests.post(DATA,data=params,timeout=(20,360))
                r.raise_for_status()
                if not zipfile.is_zipfile(io.BytesIO(r.content)):
                    raise ValueError("expected a DataLink ZIP")
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    assert z.testzip() is None and len(z.namelist())==len(ids)
                tmp=key.with_suffix(".part")
                tmp.write_bytes(r.content)
                tmp.replace(key)
                break
            except (requests.RequestException,ValueError) as exc:
                print(str(exc)[:280],flush=True)
                if i==4:
                    raise
                time.sleep(5*(i+1))
    frames=[]
    lines=[]
    with zipfile.ZipFile(key) as z:
        for k in ids:
            raw=z.read("EPOCH_PHOTOMETRY_Gaia_DR3_"+k+".csv")
            lines.extend(raw.splitlines())
            t=pd.read_csv(io.BytesIO(raw),dtype={"source_id":str,"transit_id":str,"solution_id":str})
            assert len(t) and t.source_id.eq(k).all()
            frames.append(t)
    d=pd.concat(frames,ignore_index=True)
    digest=sha256(b"\n".join(sorted(lines))).hexdigest()
    return d,key.name,digest


def data3():
    q=read("targets").sort_values("source_id")
    out=[]
    parts=[]
    for start in range(0,len(q),6):
        ids=q.iloc[start:start+6].source_id.tolist()
        d,name,digest=batch(ids)
        if start==0:
            print(d.columns.tolist(),flush=True)
        parts.append(d)
        for k in ids:
            out.append(dict(source_id=k,batch=name,sha256=digest,n=(d.source_id==k).sum()))
        if start%30==0:
            print(start+len(ids),"of",len(q),flush=True)
    save(pd.DataFrame(out),"dr3_files")
    return pd.concat(parts,ignore_index=True)


if __name__=="__main__":
    d=data3()
    print(d.source_id.nunique(),len(d),"transits")
