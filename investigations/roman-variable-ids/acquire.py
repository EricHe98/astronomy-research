"""Read only the six required Roman L4 columns. Cache masked local neighbourhoods."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time
import pyarrow.fs as fs
import pyarrow.parquet as pq
from inputs import np,pd,CACHE,read,get,OLD
from forecast import VISITS, PHASES, unit, ARC, geometry, cKDTree, deg

COLS = ["ra_psf","dec_psf","psf_flux","psf_flux_err","psf_flags","warning_flags"]
ROOT = CACHE/"l4"
EXTRA = ["OGLE-LMC-ECL-"+x for x in ("13341","48436","13655","31931","48481")]


def targets(visit):
    t = read("forecasts")
    sub = t[t.visit.eq(visit)]
    # 48436 lies on WFI05 but inside the 5 arcsec edge zone throughout
    # the long visit. Use it for component diagnostics only.
    z = sub[sub[list(PHASES)].any(axis=1) | sub.ogle.isin(EXTRA)].copy()
    edge = z.ogle.eq("OGLE-LMC-ECL-48436") & z.visit.eq("late")
    assert (z.det.eq(0)==edge).all()
    z.loc[edge,"det"] = 5
    assert not z.reserved.any() and z.det.gt(0).all()
    return z


def reserve():
    old = pd.read_csv(get("excluded.csv",OLD))
    raw = unit(old.ra_hms.map(lambda x: deg(x,True)),old.dec_dms.map(deg))
    t = read("forecasts")
    q = t[t.reserved & t.visit.eq("late")]
    return cKDTree(np.vstack([raw,unit(q.ra,q.dec)]))


def frames(visit):
    prefix,n = VISITS[visit]
    meta = geometry()
    a = meta[meta.fileSetName.str.startswith(prefix)].copy()
    a["det"] = a.detector.str[-2:].astype(int)
    a = a.sort_values(["det","exposure_start_time"])
    a["step"] = a.groupby("det").cumcount()
    assert len(a)==n*18 and a.groupby("det").size().eq(n).all()
    return a


def archive_key(key):
    return "stpubdata/roman/public/1018/L4/"+key+"_cat.parquet"


def dest(key):
    return ROOT/(key+".npz")


def retrieve(key,tree,omit,s3):
    if dest(key).is_file():
        return
    for i in range(6):
        try:
            tab = pq.read_table(archive_key(key),filesystem=s3,columns=COLS,
                                pre_buffer=False,use_threads=True)
            break
        except OSError:
            if i==5:
                raise
            time.sleep(2**(i+1))
    data = {name:tab[name].to_numpy().astype("<f8") for name in COLS}
    digest = sha256()
    for name in COLS:
        digest.update(data[name].tobytes())
    rows = np.flatnonzero(np.isfinite(data["ra_psf"]+data["dec_psf"]))
    coords = unit(data["ra_psf"][rows], data["dec_psf"][rows])
    near = np.isfinite(tree.query(coords,distance_upper_bound=26/ARC)[0])
    idx = rows[near][omit.query(coords[near])[0]*ARC>2]
    f = dest(key)
    temp = f.with_suffix(".part")
    with temp.open("wb") as out:
        np.savez(out, n=len(tab),digest=digest.hexdigest(),row=idx.astype("<i4"),
                 **{name:data[name][idx] for name in COLS})
    temp.replace(f)


def run(visit, workers, detector=None):
    ROOT.mkdir(exist_ok=True,parents=True)
    s3 = fs.S3FileSystem(anonymous=True,region="us-east-1",connect_timeout=30,request_timeout=100)
    start = time.monotonic()
    a = frames(visit)
    sub = targets(visit)
    if detector is not None:
        sub = sub[sub.det.eq(detector)]
    omit = reserve()
    jobs = []
    for det,z in sub.groupby("det"):
        tree = cKDTree(unit(z.ra,z.dec))
        v = a[a.det.eq(det)]
        n = len(v)
        for k in v.itertuples():
            if not dest(k.fileSetName).is_file():
                jobs.append((int(k.step!=n//2),det,k.step,k.fileSetName,tree))
    print(visit,len(sub),"systems,",sub.det.nunique(),"detectors,",len(jobs),"new files",flush=True)
    def work(job):
        try:
            retrieve(job[3],job[4],omit,s3)
        except OSError as exc:
            print("retry on next run",job[3],str(exc)[:170],flush=True)
            return False
        return True
    failed = 0
    with ThreadPoolExecutor(workers) as pool:
        for i,ok in enumerate(pool.map(work,sorted(jobs)),1):
            failed += int(not ok)
            if i in (1,16) or i%100==0 or i==len(jobs):
                print(visit,i,"of",len(jobs),"failed",failed,"elapsed",round(time.monotonic()-start,1),flush=True)
    if failed:
        raise RuntimeError("incomplete download, repeat to resume")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("visit",choices=["early","late","both"])
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--detector",type=int,choices=range(1,19))
    args = p.parse_args()
    for date in (["early","late"] if args.visit=="both" else [args.visit]):
        run(date,args.workers,args.detector)
