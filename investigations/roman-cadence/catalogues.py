"""Read public Roman Level 4 PSF catalogue columns. Retain small neighbourhoods in the ignored cache."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import argparse
import time
import pyarrow.fs as fs
import pyarrow.parquet as pq
from windows import *

COLS=["ra_psf","dec_psf","psf_flux","psf_flux_err","psf_flags","warning_flags"]
LOCAL=C/"patches"
MARGIN=40.
LATE_CONTROLS=[3,5,10,12,13,18]
ARC=180/np.pi*3600


def visits():
    x=archive(True)[0]
    x=x[(x.productLevel.str.contains("4"))&x.optical_element.eq("F146")].copy()
    # One stray exposure on the first date is a different field.
    a=archive()[0]
    bad=a[(a.program=="1018")&(a.ra.astype(float)>100)].fileSetName.str.split("_wfi").str[0]
    assert len(bad)==1
    x=x[~x.fileSetName.str.startswith(bad.iloc[0])].copy()
    x["date"]=np.where(x.exposure_start_time.str[:10].eq("2026-11-17"),"early","late")
    x["sca"]=x.detector.str[-2:].astype(int)
    x=x.sort_values(["sca","exposure_start_time"])
    x["step"]=x.groupby(["date","sca"]).cumcount()
    assert len(x)==864*18 and x.groupby("sca").size().eq(864).all()
    return x


def zone(s,block):
    t=read("targets")
    # Include sources wholly within the margin and partial windows alike.
    return t[t[block+"_det"]==s].copy()


def dest(a):
    folder=LOCAL if str(getattr(a,"program","1018"))=="1018" else C/"additional_patches"
    if a.fileSetName.endswith("_f087"):
        folder=C/"red_patches"
    return folder/(a.fileSetName+".npz")


def label(a):
    return f"stpubdata/roman/public/{a.program}/L4/{a.fileSetName}_cat.parquet"


def acquire(a,sky,s3):
    path=dest(a)
    if path.is_file():
        return
    for n in range(5):
        try:
            table=pq.read_table(label(a),filesystem=s3,columns=COLS,pre_buffer=False,use_threads=True)
            break
        except OSError:
            if n==4:
                raise
            time.sleep(2**(n+1))
    data={k:table[k].to_numpy().astype("<f8") for k in COLS}
    raw=sha256()
    for k in COLS:
        raw.update(data[k].tobytes())
    good=np.isfinite(data["ra_psf"]+data["dec_psf"])
    j=np.flatnonzero(good)
    points=unit(data["ra_psf"][j],data["dec_psf"][j])
    # A single nearest-target query selects the union, without duplicating a row.
    distance,_=sky.query(points,distance_upper_bound=MARGIN/ARC)
    idx=j[np.isfinite(distance)]
    temp=path.with_suffix(".part")
    with temp.open("wb") as out:
        np.savez(out,n=len(table),digest=raw.hexdigest(),row=idx.astype("<i4"),
                 **{k:data[k][idx] for k in COLS})
    temp.replace(path)


def run(block,scas,workers):
    LOCAL.mkdir(parents=True,exist_ok=True)
    s3=fs.S3FileSystem(anonymous=True,region="us-east-1")
    x=visits()
    begin=time.monotonic()
    for sca in scas:
        q=zone(sca,block)
        if q.empty:
            print("No interior targets",sca,block,flush=True)
            continue
        tree=cKDTree(unit(q.ra,q.dec))
        a=list(x[(x.date==block)&(x.sca==sca)].itertuples())
        todo=[r for r in a if not dest(r).is_file()]
        print(block,sca,"targets",len(q),"catalogues to fetch",len(todo),flush=True)
        with ThreadPoolExecutor(workers) as pool:
            for i,_ in enumerate(pool.map(lambda z:acquire(z,tree,s3),todo),1):
                if i==1 or i%100==0:
                    print(sca,i,"elapsed",round(time.monotonic()-begin,1),flush=True)
        assert all(dest(r).is_file() for r in a)
        print("complete",block,sca,len(a),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("block",choices=["early","late"])
    p.add_argument("--sca",nargs="+",type=int,default=list(range(1,19)))
    p.add_argument("--workers",type=int,default=6)
    args=p.parse_args()
    run(args.block,args.sca,args.workers)
