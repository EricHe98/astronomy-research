"""Measure local time series with disjoint scale stars and brightness controls.

Adapted from the Roman schedule study, commit a1f7819, lightcurves.py.
All catalogue matches inside 2 arcsec remain available for inspection.
"""
import argparse
import warnings
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from acquire import dest, manifest, centres
from footprints import unit, ARC, VISITS, cKDTree
from catalogues import CACHE, np, pd, read

LOCAL = CACHE/"registered"
REASONS = ["ok","registration","no_row","multiple","flag","photometry","scale"]


def med(a,axis=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        return np.nanmedian(a,axis=axis)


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


def references(star,ref,n):
    d = np.linalg.norm(ref.sky-unit(star.ra,star.dec),axis=1)*ARC
    inner = np.flatnonzero(d<=2)
    inner = inner[np.argsort(d[inner],kind="stable")]
    outer = np.flatnonzero((d>2)&(d<25)&(ref.code==0))
    dist,_ = ref.tree.query(ref.sky[outer],k=2)
    good = outer[dist[:,1]*ARC>.45]
    # Reserve comparison stars before making a disjoint frame-scale sample.
    controls = []
    for i in inner[(d[inner]<=.5)&(ref.code[inner]==0)]:
        diff = abs(np.log(ref.flux[outer]/ref.flux[i]))
        order = np.argsort(diff,kind="stable")
        controls.extend(outer[order[diff[order]<=np.log(2)][:100]])
    controls = np.unique(np.asarray(controls,dtype=int))
    remaining = good[~np.isin(good,controls)]
    cal = remaining[np.argsort(ref.err[remaining]/ref.flux[remaining],kind="stable")[:80]]
    ix = np.r_[inner,controls,cal]
    role = np.repeat(["near","control","cal"],[len(inner),len(controls),len(cal)]).astype("<U8")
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


def clocks(v,visit):
    a = pd.read_csv(CACHE/"anchors.csv").query("visit==@visit").sort_values("mjd")
    mid = v.mjd.to_numpy()
    assert np.allclose(mid[[0,len(mid)//2-1,-1]],a.mjd,rtol=0,atol=1e-8)
    # Pinned exposure anchors are heliocentric light seconds from L2 BCRS.
    offset = get_body_barycentric("sun",Time(a.mjd,format="mjd",scale="utc")).xyz.to_value("km").T/299792.458
    xyz = a[["x_s","y_s","z_s"]].to_numpy()+offset
    interp = np.column_stack([np.interp(mid,a.mjd,p) for p in xyz.T])
    return Time(mid,format="mjd",scale="utc").tcb.jd-2455197.5,interp


def extract(visit,v,subset):
    key = v.key.iloc[len(v)//2]
    ref = Field(key)
    series = {s.name:references(s,ref,len(v)) for s in subset.itertuples()}
    t,pos = clocks(v,visit)
    for j,a in enumerate(v.itertuples()):
        w = Field(a.key)
        assert w.n==a.sources and w.digest==a.columns_sha256
        for z in series.values():
            register(z,w,j)
    for s in subset.itertuples():
        bjd = t+pos@unit(s.ra,s.dec)/86400
        file = path(visit,s.name)
        tmp = file.with_suffix(".part")
        with tmp.open("wb") as out:
            np.savez(out,**series[s.name],bjd=bjd,refkey=key,listed=v.listed.to_numpy())
        tmp.replace(file)


def run(visit,ready=False,redo=False):
    LOCAL.mkdir(exist_ok=True,parents=True)
    q = centres(read("positions"),visit)
    m = manifest(visit)
    for det,g in q.groupby("det"):
        v = m[m.det.eq(det)]
        assert np.array_equal(v.step,np.arange(VISITS[visit][1]))
        if not redo and all(path(visit,k).exists() for k in g.name):
            continue
        if not all(dest(key).exists() for key in v.key):
            if ready:
                continue
            raise RuntimeError(f"Missing archive material for {visit} {det}")
        extract(visit,v,g)
        print(visit,det,len(g),"positions",flush=True)
    print(visit,sum(path(visit,k).exists() for k in q.name),"of",len(q),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--ready",action="store_true")
    p.add_argument("--redo",action="store_true")
    a=p.parse_args()
    for visit in VISITS:
        run(visit,a.ready,a.redo)
