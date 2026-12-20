"""Obtain the preselected TESS 11x11 FFIs, preserving every requested sector.

The returned staging URL and ZIP timestamps are ephemeral. Record the original
MAST request, the array and WCS hashes, and the names of the contributing FFIs.
"""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import argparse
import io
import time
import zipfile
import requests
from astropy.io import fits
from astropy.wcs import WCS
from census import HERE,CACHE,pd,np,save

URL="https://mast.stsci.edu/tesscut/api/v0.1/astrocut"
OUT=CACHE/"tess"
D={"source_id":str,"dr4":str,"dr3":str}


def read(tag):
    return pd.read_csv(HERE/(tag+".csv"),dtype=D)


def roster(part):
    if part=="pilot":
        x=read("pilot")
        d=read("pilot_sectors")
        d=d[d.ogle.isin(read("pilot_forecast").query("useful").ogle)].copy()
        d=d.merge(x[["ogle","source_id","ra","dec"]],on="ogle",validate="many_to_one")
        assert len(d)==36
    elif part in ("control","remaining"):
        x=read("control_order")
        d=read("control_sectors")
        d=d[d.use.eq(part=="control")].merge(x[["paired","source_id","ra","dec"]],
                         on=["source_id","paired"],validate="many_to_one")
        assert len(d)==(80 if part=="control" else 478) and d.ogle.nunique()==20
    elif part=="new":
        x=read("candidates")
        d=read("new_sectors")
        d=d[d.ogle.isin(read("new_forecast").query("use").ogle)].copy()
        d=d.merge(x[["ogle","source_id","ra","dec"]],on="ogle",validate="many_to_one")
    assert not d.duplicated(["source_id","sector"]).any()
    return d[["ogle","source_id","ra","dec","sector","camera","ccd"]].sort_values(["ogle","sector"])


def location(a):
    return OUT/(a.source_id+f"_s{a.sector:04d}.fits")


def check(path,a):
    with fits.open(path,memmap=False) as h:
        assert len(h)==3 and h[1].name=="PIXELS"
        t=h[1].data
        head=h[1].header
        for k in ("sector","camera","ccd"):
            assert int(head[k])==getattr(a,k)
        assert abs(head["RA_OBJ"]-a.ra)<1e-5 and abs(head["DEC_OBJ"]-a.dec)<1e-5
        assert head["BJDREFI"]==2457000 and head["TIMESYS"]=="TDB"
        assert t["FLUX"].shape==(len(t),11,11) and len(t)>0
        w=WCS(h[2].header,naxis=2)
        col,row=w.all_world2pix([[a.ra,a.dec]],0)[0]
        assert 3<=col<8 and 3<=row<8
        hn=sha256()
        for k,fmt in [("TIME","<f8"),("QUALITY","<i8"),("FLUX","<f4"),("FLUX_ERR","<f4")]:
            arr=np.array(t[k],dtype=fmt)
            if arr.dtype.kind=="f":
                arr[np.isnan(arr)]=np.nan
            hn.update(arr.tobytes())
        names="\n".join(str(f).strip() for f in t["FFI_FILE"]).encode()
        wc=np.r_[w.wcs.crpix,w.wcs.crval,w.pixel_scale_matrix.ravel()].astype("<f8")
        return dict(rows=len(t),clean=int((t["QUALITY"]==0).sum()),start=head["TSTART"],
                    stop=head["TSTOP"],seconds=head["TIMEDEL"]*86400,column=col,row=row,
                    array_sha256=hn.hexdigest(),names_sha256=sha256(names).hexdigest(),
                    wcs_sha256=sha256(wc.tobytes()).hexdigest())


def acquire(a):
    p=location(a)
    params=dict(ra=f"{a.ra:.10f}",dec=f"{a.dec:.10f}",x=11,y=11,sector=a.sector)
    url=requests.Request("GET",URL,params=params).prepare().url
    rec={k:getattr(a,k) for k in ["ogle","source_id","sector","camera","ccd"]}
    rec.update(url=url)
    if p.exists():
        return dict(**rec,**check(p,a))
    for i in range(4):
        try:
            with requests.get(url,timeout=(30,300)) as r:
                r.raise_for_status()
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    names=[k for k in z.namelist() if k.endswith(".fits")]
                    if len(names)!=1:
                        raise OSError(f"Returned {len(names)} FITS files for one sector")
                    tmp=p.with_suffix(".part")
                    tmp.write_bytes(z.read(names[0]))
            details=check(tmp,a)
            tmp.replace(p)
            return dict(**rec,**details)
        except (requests.RequestException,OSError,zipfile.BadZipFile) as exc:
            print(a.ogle,a.sector,"try",i+1,type(exc).__name__,flush=True)
            if i==3:
                return dict(**rec,error=type(exc).__name__)
            time.sleep(6*2**i)


def main():
    cmd=argparse.ArgumentParser()
    cmd.add_argument("part",choices=["pilot","control","remaining","new","all"])
    cmd.add_argument("--workers",type=int,default=2,choices=[1,2])
    opts=cmd.parse_args()
    parts=["control","pilot","remaining","new"] if opts.part=="all" else [opts.part]
    OUT.mkdir(exist_ok=True,parents=True)
    jobs=[roster(part) for part in parts]
    jobs=pd.concat([d for d in jobs if len(d)],ignore_index=True) if any(map(len,jobs)) else jobs[0]
    assert not jobs.duplicated(["source_id","sector"]).any()
    print("TESS sectors requested",len(jobs),flush=True)
    rows=[]
    with ThreadPoolExecutor(opts.workers) as pool:
        for i,r in enumerate(pool.map(acquire,jobs.itertuples()),1):
            rows.append(r)
            if i%4==0 or i==len(jobs) or "error" in r:
                print(i,len(jobs),r["ogle"],r["sector"],r.get("rows",r.get("error")),flush=True)
    if rows:
        z=pd.DataFrame(rows)
        save(z,"tess_"+opts.part)
        if "error" in z.columns:
            raise IOError("Missing sectors. Retry and account for any persistent losses.")


if __name__=="__main__":
    main()
