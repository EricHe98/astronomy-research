"""Fetch G photometry from ESA DataLink. Do not inspect newer solution or OGLE period tables.

Adapted from the public Roman field audit (44b420d). The complete server responses
remain in the ignored local cache. Evidence hashes exclude ZIP timestamps and row order.
"""
from hashlib import sha256
import argparse
import io
import time
import zipfile
import requests
from census import HERE,CACHE,SOURCES,pd,np,save,get

SERVER="https://gea.esac.esa.int/data-server/data"
RENORM="https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-coefficients-for-photometric-error-renormalization.zip"
SIZE=16
DTYPES={"id":str,"source_id":str,"dr4":str,"transit_id":str,"solution_id":str}
FIELDS={
    3:["source_id","transit_id","g_transit_time","g_transit_flux","g_transit_flux_error",
       "g_transit_mag","rejected_by_photometry","variability_flag_g_reject"],
    4:["source_id","transit_id","g_obs_time","g_flux","g_flux_error","g_mag","g_n_obs",
       "phot_ccd_proc_flags","transit_proc_flags"]
}


def read(name):
    return pd.read_csv(HERE/(name+".csv"),dtype=DTYPES)


def correction():
    b=get("renorm.zip",RENORM)
    assert sha256(b).hexdigest()=="5f77c4e58643d855f63cd8d1894b8c5bfc169fa9c2eafd85fc6308885cb1fd3f"
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        fname=next(n for n in z.namelist() if n.endswith("/AdditionalErrorsGfov.csv"))
        return pd.read_csv(io.BytesIO(z.read(fname)))


def plan(release):
    a=read("links")
    assert len(a)==5547 and a.source_id.is_unique
    if release==4:
        a=a[a.status.eq("retrieve")].copy()
        assert len(a)==5534 and a.dr4.is_unique
    key="source_id" if release==3 else "dr4"
    assert a[key].str.fullmatch("[0-9]{18,19}").all()
    ids=sorted(a[key])
    # No singleton batches. A single-source request can use another archive format.
    for start in range(0,len(ids),SIZE):
        batch=ids[start:start+SIZE]
        assert len(batch)>1
        yield batch


def location(r,ids):
    sig=sha256(",".join(ids).encode()).hexdigest()[:20]
    return CACHE/("dr"+str(r))/(sig+(".zip" if r==3 else ".csv"))


def parse(raw,r,ids):
    if r==3:
        if not zipfile.is_zipfile(io.BytesIO(raw)):
            raise ValueError("DR3 response was not a ZIP archive")
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            assert len(z.namelist())==len(ids)
            parts=[z.read("EPOCH_PHOTOMETRY_Gaia_DR3_"+k+".csv") for k in ids]
    else:
        if not raw.startswith(b"solution_id,source_id,transit_id,"):
            raise ValueError("DR4 response was not the expected table")
        parts=[raw]
    rows=[pd.read_csv(io.BytesIO(b),dtype=DTYPES,usecols=FIELDS[r]) for b in parts]
    t=pd.concat(rows,ignore_index=True)
    assert set(t.source_id)==set(ids)
    assert t.transit_id.str.fullmatch(r"[0-9]+").all()
    assert not t.duplicated(["source_id","transit_id"]).any()
    digest=sha256(b"\n".join(sorted(l for b in parts for l in b.splitlines()))).hexdigest()
    return t,digest


def load(r,ids,session=None):
    f=location(r,ids)
    if f.exists():
        return parse(f.read_bytes(),r,ids)
    if session is None:
        raise FileNotFoundError(f"Run epochs.py {r} to populate the cache first")
    f.parent.mkdir(parents=True,exist_ok=True)
    params=dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",ID=",".join(ids),RELEASE="Gaia DR"+str(r),
                DATA_STRUCTURE="DATAMODEL_STANDARD" if r==3 else "DATAMODEL_GAIA",
                FORMAT="csv",VALID_DATA="false")
    for j in range(5):
        try:
            response=session.post(SERVER,data=params,timeout=(20,420))
            response.raise_for_status()
            value=parse(response.content,r,ids)
            tmp=f.with_suffix(".part")
            tmp.write_bytes(response.content)
            tmp.replace(f)
            return value
        except (requests.RequestException,ValueError,KeyError,zipfile.BadZipFile) as exc:
            print(r,ids[0],j,str(exc)[:140],flush=True)
            if j==4:
                raise
            time.sleep(5*(j+1))


def all_data(r):
    files=read("files"+str(r)).set_index("id")
    parts=[]
    for ids in plan(r):
        t,h=load(r,ids)
        # The first and last strings and the full identifier list must match.
        b=files.loc[ids]
        assert b.sha256.eq(h).all() and b.n.sum()==len(t)
        parts.append(t)
    t=pd.concat(parts,ignore_index=True).sort_values(["source_id","transit_id"])
    assert len(t)==files.n.sum() and t.source_id.nunique()==len(files)
    return t


def acquire(r,s,limit=0):
    start=time.monotonic()
    rows=[]
    for j,ids in enumerate(plan(r)):
        if limit and j>=limit:
            return
        t,h=load(r,ids,s)
        count=t.source_id.value_counts()
        rows.extend(dict(id=k,n=count[k],file=location(r,ids).name,sha256=h) for k in ids)
        if j%20==0:
            print("DR",r,j,len(rows),len(t),round(time.monotonic()-start,2),"seconds",flush=True)
    a=pd.DataFrame(rows)
    save(a,"files"+str(r))
    print("DR",r,"stars",len(a),"transits",a.n.sum(),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("release",choices=["3","4","both"],default="both",nargs="?")
    p.add_argument("--limit",type=int,default=0,help="Request-format check only. No evidence files.")
    args=p.parse_args()
    with requests.Session() as session:
        for release in ([3,4] if args.release=="both" else [int(args.release)]):
            acquire(release,session,args.limit)
    if not args.limit:
        correction()
        save(pd.DataFrame(SOURCES),"correction_source")
