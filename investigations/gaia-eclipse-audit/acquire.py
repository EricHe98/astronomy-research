"""Cache only local, non-reserved parts of the Roman commissioning catalogues."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import argparse
import io
import time
import pyarrow.fs as fs
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from catalogues import CACHE,CLOCKS,FILES,pd,np,read,save,download
from footprints import unit, ARC, VISITS, archive, count

COLS = ["ra_psf","dec_psf","psf_flux","psf_flux_err","psf_flags","warning_flags"]
ROOT = CACHE/"sources"
RESERVED = "https://raw.githubusercontent.com/EricHe98/roman-m13g/458a491c95858be02c61bec340d77265f5eb5787/investigations/lmc/sample/sample.csv"


def sexagesimal(s,hour=False):
    a,b,c = map(float,s.replace(":"," ").split())
    return (-1 if a<0 else 1)*(abs(a)+b/60+c/3600)*(15 if hour else 1)


def reserve():
    raw = pd.read_csv(io.BytesIO(download("reserved.csv",RESERVED)))
    assert len(raw)==27
    first = unit(raw.ra_hms.map(lambda s:sexagesimal(s,True)),raw.dec_dms.map(sexagesimal))
    f = pd.read_csv(CACHE/"forecasts.csv")
    s = f[f.reserved & (f.visit=="late")]
    return cKDTree(np.vstack([first,unit(s.ra,s.dec)]))


def plan():
    gaia = read("field")
    gaia = gaia[gaia.in_period & gaia.late_inside].copy()
    gaia["name"] = "DR3_"+gaia.source_id
    gaia["ra"] += 10.91*gaia.pmra.fillna(0)/(3.6e6*np.cos(np.deg2rad(gaia.dec)))
    gaia["dec"] += 10.91*gaia.pmdec.fillna(0)/3.6e6
    known = read("roman_controls")
    known = known[~known.reserved].rename(columns={"ogle":"name"}).copy()
    known["pmra"],known["pmdec"] = 0.,0.
    meta = archive()
    for v in VISITS:
        count(known,meta,v)
        download("manifest_"+v+".csv",CLOCKS+"sources_"+v+".csv")
    download("anchors.csv",CLOCKS+"anchors.csv")
    keys = ["name","ra","dec"]+[v+"_"+k for v in VISITS for k in ["inside","visible","det","core"]]
    q = pd.concat([gaia[keys],known[keys]],ignore_index=True)
    assert q.name.is_unique and len(q)==289 and q.late_inside.all()
    assert reserve().query(unit(q.ra,q.dec))[0].min()*ARC>2
    save(q,"positions")
    save(pd.DataFrame(FILES.values()),"roman_inputs")
    print("Positions",len(q),"early visible",q.early_visible.gt(0).sum(),"early core",q.early_inside.sum(),flush=True)
    return q


def centres(q,v):
    z = q.rename(columns={v+"_det":"det"}).copy()
    # For any edge-only early coverage determine the detector even when
    # the position never satisfies the 5 arcsecond interior condition.
    for i in z.index[(z.det==0)&(z[v+"_visible"]>0)]:
        xyz = unit(z.at[i,"ra"],z.at[i,"dec"])
        meta = archive()
        w = meta[meta.fileSetName.str.startswith(VISITS[v][0])]
        dets = []
        for r in w.itertuples():
            pts = np.fromstring(r.s_region.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2)
            a = unit(*pts.T)
            b = np.cross(a,np.roll(a,1,axis=0))
            if ((b@xyz)*np.sign(b@a.mean(0))>0).all():
                dets.append(int(r.detector[-2:]))
        z.at[i,"det"] = np.bincount(dets).argmax()
    return z[z.det>0]


def manifest(v):
    z = pd.read_csv(CACHE/("manifest_"+v+".csv")).sort_values(["det","step"])
    assert z.key.is_unique and len(z)==18*VISITS[v][1] and z.visit.eq(v).all()
    return z


def archive_key(key):
    return "stpubdata/roman/public/1018/L4/"+key+"_cat.parquet"


def dest(key):
    return ROOT/(key+".npz")


def retrieve(key,tree,omit,s3,expected):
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
    if digest.hexdigest()!=expected:
        raise ValueError('Source columns changed since previous archive inventory: '+key)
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



def run(q,v,workers):
    ROOT.mkdir(exist_ok=True,parents=True)
    s3 = fs.S3FileSystem(anonymous=True,region="us-east-1",connect_timeout=30,request_timeout=100)
    omit = reserve()
    meta = manifest(v)
    jobs = []
    sub = centres(q,v)
    for det,g in sub.groupby("det"):
        tree = cKDTree(unit(g.ra,g.dec))
        f = meta[meta.det==det]
        for a in f.itertuples():
            if not dest(a.key).is_file():
                jobs.append((int(a.step!=len(f)//2),int(det),int(a.step),a.key,tree,a.columns_sha256))
    print(v,len(sub),"positions",sub.det.nunique(),"detectors",len(jobs),"uncached files",flush=True)
    failures = 0
    start = time.monotonic()
    def work(job):
        try:
            retrieve(job[3],job[4],omit,s3,job[5])
        except OSError as exc:
            print("Retry needed",job[3],str(exc)[:120],flush=True)
            return False
        return True
    with ThreadPoolExecutor(workers) as pool:
        for i,ok in enumerate(pool.map(work,sorted(jobs)),1):
            failures += int(not ok)
            if i in [1,18,len(jobs)] or i%250==0:
                print(v,i,"of",len(jobs),"failures",failures,"seconds",round(time.monotonic()-start),flush=True)
    return failures


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--visit",choices=["early","late","both","plan"],default="both")
    p.add_argument("--workers",type=int,default=8)
    a = p.parse_args()
    q = plan()
    runlist = ["early","late"] if a.visit=="both" else ([] if a.visit=="plan" else [a.visit])
    if sum(run(q,v,a.workers) for v in runlist):
        raise RuntimeError("Run again to retrieve missing sources.")
