"""Extract all watched positions and local comparison stars on both visits."""
import argparse
import time
import warnings
from astropy.time import Time
from acquire import targets, full_targets, frames, dest, supplement_needed
from forecast import unit, ARC, cKDTree
from inputs import CACHE, np, pd, get, read, save, FILES

LOCAL = CACHE/"registered"
LIST = "https://roman-docs.stsci.edu/files/278176941/278176948/1/1796739031571/visits_M.csv"
REASONS = ["ok","registration","no_row","multiple","flag","photometry","scale"]


def med(a,axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        return np.nanmedian(a,axis=axis)


def exposure_times(v, visit):
    # MAST times are UTC starts. Check the offset against midpoints on both ends
    # and in the middle before using the same offset within a visit.
    meta = read("anchors")
    a = meta[meta.visit.eq(visit)]
    t = Time(v.exposure_start_time.str[:23].tolist(),format="isot",scale="utc").mjd
    picks = np.array([0,len(t)//2-1,len(t)-1])
    offset = a.mjd.to_numpy()-t[picks]
    assert np.ptp(offset)*86400 < .1
    mid = t+np.median(offset)
    positions = a[["x_s","y_s","z_s"]].to_numpy()
    frac = (mid-mid[0])/(mid[-1]-mid[0])
    ephemeris = positions[0]+frac[:,None]*(positions[-1]-positions[0])
    return mid,ephemeris


def listed():
    x = pd.read_csv(get("visits_M.csv",LIST),dtype={"visit_id":str})
    assert len(x)==795 and x.visit_id.is_unique
    return set(x.visit_id)


class Field:
    def __init__(self,key):
        with np.load(dest(key)) as a:
            self.sky = unit(a["ra_psf"],a["dec_psf"])
            self.tree = cKDTree(self.sky)
            self.ra,self.dec,self.row = a["ra_psf"],a["dec_psf"],a["row"]
            self.flux,self.err = a["psf_flux"],a["psf_flux_err"]
            flags = (a["psf_flags"]!=0)|(a["warning_flags"]!=0)
            bad = (~np.isfinite(self.flux+self.err)|(self.flux<=0)|(self.err<=0)
                   |(self.err>.2*self.flux))
            self.code = np.select([flags,bad],[4,5],0).astype("u1")
            self.n,self.digest = int(a["n"]),str(a["digest"])


def references(star,ref,n,control_first=False):
    sky = unit(star.ra,star.dec)
    d = np.linalg.norm(ref.sky-sky,axis=1)*ARC
    # All rows within two arcseconds, including those flagged in the reference.
    inner = np.flatnonzero(d<=2)
    inner = inner[np.argsort(d[inner],kind="stable")]
    target = inner[0] if len(inner) and d[inner[0]]<=.5 else -1
    outer = np.flatnonzero((d>2)&(d<25)&(ref.code==0))
    dist,_ = ref.tree.query(ref.sky[outer],k=2)
    good = outer[dist[:,1]*ARC>.45]
    cal = good[np.argsort(ref.err[good]/ref.flux[good])[:80]]
    other = outer if control_first else outer[~np.isin(outer,cal)]
    f0 = ref.flux[target] if target!=-1 else np.nan
    if not np.isfinite(f0) or f0<=0:
        f0 = np.median(ref.flux[outer]) if len(outer) else 1
    diff = abs(np.log(ref.flux[other]/f0))
    keep = np.argsort(diff)
    controls = other[keep[diff[keep]<=np.log(2)][:100]]
    if control_first:
        remaining = good[~np.isin(good,controls)]
        cal = remaining[np.argsort(ref.err[remaining]/ref.flux[remaining])[:80]]
    ix = np.r_[inner,controls,cal]
    role = np.repeat(["near","control","cal"],[len(inner),len(controls),len(cal)]).astype("<U8")
    role[ix==target] = "target"
    dims = (n,len(ix))
    return dict(sky=ref.sky[ix],ra=ref.ra[ix],dec=ref.dec[ix],row=ref.row[ix],sep=d[ix],
                role=role,reference=ref.flux[ix],reference_code=ref.code[ix],
                code=np.ones(dims,"u1"),flux=np.full(dims,np.nan),err=np.full(dims,np.nan),
                shift=np.full((n,3),np.nan),ties=np.zeros(n,int))


def register(z,field,j):
    a = z["sky"]
    tie = a[z["role"]=="cal"]
    step = np.zeros(3)
    if len(tie)<12 or len(field.sky)<2:
        return
    for radius in [.25,.12,.08]:
        d,i = field.tree.query(tie+step)
        ok = (d*ARC<=radius)&(field.code[i]==0)
        if ok.sum()<12:
            return
        step = np.median(field.sky[i[ok]]-tie[ok],axis=0)
    z["shift"][j],z["ties"][j] = step,ok.sum()
    d,i = field.tree.query(a+step,k=2)
    r = i[:,0]
    close = d[:,0]*ARC<=.08
    dup = np.bincount(r[close],minlength=len(field.sky))[r]>1
    code = np.select([~close,dup|(d[:,1]*ARC<=.08)],[2,3],field.code[r].astype(int)).astype("u1")
    z["code"][j] = code
    ok = code==0
    z["flux"][j,ok] = field.flux[r[ok]]
    z["err"][j,ok] = field.err[r[ok]]


def calibrated(z,use):
    # Estimate each calibration star's level using this watch only.
    f = z["flux"][use]
    code = z["code"][use].copy()
    c = (z["role"]=="cal")&(np.isfinite(f).sum(axis=0)>=.75*len(f))
    y = f[:,c]
    ratio = y/med(y,axis=0)
    n = np.isfinite(ratio).sum(axis=1)
    scale = med(ratio,axis=1)
    scale[n<12] = np.nan
    code[(code==0)&~np.isfinite(scale[:,None])] = 6
    return f/scale[:,None],code,n


def path(visit,name):
    return LOCAL/(visit+"-"+name+".npz")


def extract(visit,det,v,z,known,control_first=False,folder=LOCAL):
    refkey = v.fileSetName.iloc[len(v)//2]
    ref = Field(refkey)
    fields = {s.ogle:references(s,ref,len(v),control_first) for s in z.itertuples()}
    mid,pos = exposure_times(v,visit)
    rows = []
    for j,a in enumerate(v.itertuples()):
        w = Field(a.fileSetName)
        rows.append(dict(visit=visit,det=det,step=j,key=a.fileSetName,listed=a.fileSetName[1:20] in known,
                         mjd=mid[j],sources=w.n,kept=len(w.sky),columns_sha256=w.digest))
        for k in fields.values():
            register(k,w,j)
    detail = pd.DataFrame(rows)
    for s in z.itertuples():
        k = fields[s.ogle]
        hjd = mid+2400000.5+(pos@unit(s.ra,s.dec))/86400
        assert max(abs(hjd[0]-s.start),abs(hjd[-1]-s.end))*86400<.2
        np.savez(folder/(visit+"-"+s.ogle+".npz"),**k,hjd=hjd,
                 listed=detail.listed.to_numpy(),refkey=refkey)
    detail.to_csv(folder/(visit+"-"+str(det)+".csv"),index=False,lineterminator="\n")


def run(visit,ready,redo):
    LOCAL.mkdir(exist_ok=True,parents=True)
    original = set(targets(visit).ogle)
    q = full_targets(visit)
    x = frames(visit)
    known = listed()
    begin = time.monotonic()
    logs = []
    for det,z in q.groupby("det"):
        v = x[x.det.eq(det)].sort_values("step")
        checkpoint = LOCAL/(visit+"-"+str(det)+".csv")
        if redo or not checkpoint.exists() or not all(path(visit,n).exists() for n in z.ogle):
            updated = not set(z.ogle).issubset(original)
            if any(supplement_needed(k,updated) for k in v.fileSetName):
                if ready:
                    continue
                raise RuntimeError(f"Need complete L4 coverage for {visit} WFI{det:02d}")
            extract(visit,det,v,z,known)
            print(visit,det,len(z),round(time.monotonic()-begin,1),flush=True)
        logs.append(pd.read_csv(checkpoint))
    if len(logs)==q.det.nunique():
        out = pd.concat(logs,ignore_index=True)
        count = 216 if visit=="early" else 579
        assert len(out)==len(x) and out.listed.sum()==18*count
        save(out,"sources_"+visit)
        save(pd.DataFrame([FILES["visits_M.csv"]]),"visit_list")
        print("complete",visit,len(out),len(q))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("visit",choices=["early","late"])
    p.add_argument("--ready",action="store_true")
    p.add_argument("--redo",action="store_true")
    args = p.parse_args()
    run(args.visit,args.ready,args.redo)
