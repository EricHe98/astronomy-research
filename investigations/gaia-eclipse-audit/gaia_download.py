"""ESA Gaia DataLink. Fetch all DR4 FoV transits, including rejected measurements."""
from hashlib import sha256
import io
import time
import pandas as pd
import requests
from catalogues import CACHE as C,read,save,download,FILES
import zipfile

DATA="https://gea.esac.esa.int/data-server/data"
GDIR=C/"dr4-photometry"


def payload(ids):
    return dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",ID=",".join(map(str,ids)),RELEASE="Gaia DR4",
                DATA_STRUCTURE="DATAMODEL_GAIA",FORMAT="csv",VALID_DATA="false")


def one(part,folder=GDIR,product="EPOCH_PHOTOMETRY"):
    ids=part.dr4.astype(str).to_list()
    file=folder/(ids[0]+"-"+ids[-1]+".csv")
    if not file.exists():
        for j in range(3):
            try:
                params=payload(ids)
                params["RETRIEVAL_TYPE"]=product
                r=requests.post(DATA,data=params,timeout=(20,540))
                r.raise_for_status()
                if not r.content.startswith(b"solution_id,source_id,transit_id,"):
                    raise ValueError("unexpected DataLink format")
                tmp=file.with_suffix(".part")
                tmp.write_bytes(r.content)
                tmp.replace(file)
                break
            except (requests.RequestException,ValueError):
                if j==2:
                    raise
                time.sleep(6*(j+1))
    raw=file.read_bytes()
    d=pd.read_csv(io.BytesIO(raw),dtype={"source_id":str,"transit_id":str,"solution_id":str})
    assert set(d.source_id).issubset(ids)
    if product=="EPOCH_PHOTOMETRY":
        assert set(d.source_id)==set(ids)
    digest=sha256(b"\n".join(sorted(raw.splitlines()))).hexdigest()
    return d.sort_values(["source_id","transit_id"]),file.name,digest


def data():
    GDIR.mkdir(parents=True,exist_ok=True)
    table=read("links").query("status=='retrieve'").sort_values("dr4")
    assert len(table)==293 and table.dr4.is_unique
    out=[]
    parts=[]
    # Keep DataLink batches small. Avoid a singleton response for the last ID.
    edges=[*range(0,289,4),291,293]
    for start,stop in zip(edges,edges[1:]):
        t=table.iloc[start:stop]
        d,name,digest=one(t)
        parts.append(d)
        for a in t.itertuples():
            out.append(dict(source_id=a.source_id,dr4=a.dr4,batch=name,sha256=digest,
                            n=sum(d.source_id==str(a.dr4))))
        if start%40==0:
            print(stop,"of",len(table),flush=True)
    save(pd.DataFrame(out),"gaia_files")
    return pd.concat(parts,ignore_index=True).rename(columns={"source_id":"dr4"})


def correction():
    name="renorm.zip"
    b=download(name,"https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-coefficients-for-photometric-error-renormalization.zip")
    assert sha256(b).hexdigest()=="5f77c4e58643d855f63cd8d1894b8c5bfc169fa9c2eafd85fc6308885cb1fd3f"
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        fname=next(n for n in z.namelist() if n.endswith("/AdditionalErrorsGfov.csv"))
        coeff=pd.read_csv(io.BytesIO(z.read(fname)))
    source=FILES[name].copy()
    source.update(rows=len(coeff),member=fname)
    save(pd.DataFrame([source]),"g_calibration")
    return coeff


if __name__=="__main__":
    correction()
    v=data()
    print(v.dr4.nunique(),len(v),"transits",read("gaia_files").batch.nunique(),"batches")
