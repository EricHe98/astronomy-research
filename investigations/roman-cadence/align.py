"""Tie each Roman visit to its first usable footprint. Keep distinct control and zero-point stars."""
import warnings
from catalogues import *
from dataclasses import dataclass

SERIES=C/"aligned"
# Failed positions, ambiguous matches and rejected points are distinct in the audit.
REASONS=["used","outside","unmatched","duplicate","flag","photometry","zero_point"]


def interior(source,frames):
    """Repeat the 5 arcsec boundary test for partial windows."""
    p=unit(source.ra,source.dec)
    keep=[]
    for geom in frames.s_region:
        v=np.fromstring(geom.removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2)
        a=unit(*v.T)
        normal=np.cross(a,np.roll(a,-1,axis=0))
        normal/=np.linalg.norm(normal,axis=1)[:,None]
        normal*=np.sign(normal@a.mean(axis=0))[:,None]
        keep.append((normal@p).min()>np.sin(5/ARC))
    return np.array(keep)


@dataclass
class Field:
    def __init__(self,v):
        with np.load(dest(v)) as z:
            self.sky=unit(z["ra_psf"],z["dec_psf"])
            self.ra=z["ra_psf"]
            self.dec=z["dec_psf"]
            self.row=z["row"]
            self.n=int(z["n"])
            self.digest=str(z["digest"])
            self.flux=z["psf_flux"]
            self.err=z["psf_flux_err"]
            flag=(z["psf_flags"]!=0)|(z["warning_flags"]!=0)
        bad=~np.isfinite(self.flux+self.err)|(self.flux<=0)|(self.err<=0)|(self.err>.2*self.flux)
        self.code=np.select([flag,bad],[4,5],default=0).astype("u1")
        self.tree=cKDTree(self.sky)


def references(a,v):
    target=unit(a.ra,a.dec)
    d=np.linalg.norm(v.sky-target,axis=1)*ARC
    usable=v.code==0
    bydist=np.argsort(d)
    inner=bydist[d[bydist]<=2]
    choices=inner[usable[inner]&(d[inner]<=.35)]
    src=int(choices[0]) if choices.size else -1
    ref=v.flux[src] if src>=0 else 18000.
    keep=np.flatnonzero(usable&(d>2)&(d<40))
    near,_=v.tree.query(v.sky[keep],k=2)
    # Keep the closest 256 flux matches as controls, including crowded sources.
    ratio=v.flux[keep]/ref
    order=np.argsort(abs(np.log(ratio)))
    control=keep[order[abs(np.log(ratio[order]))<=np.log(1.5)][:256]]
    # Separate, well-resolved stars determine shifts and a median flux zero point.
    cal=keep[(near[:,1]*ARC>.45)&~np.isin(keep,control)]
    cal=cal[np.argsort(v.err[cal]/v.flux[cal])[:160]]
    idx=np.r_[inner,control,cal]
    role=np.repeat(["near","control","cal"],[len(inner),len(control),len(cal)]).astype("<U8")
    role[idx==src]="target"
    return dict(sky=v.sky[idx],flux0=v.flux[idx],ra=v.ra[idx],dec=v.dec[idx],
                row=v.row[idx],sep=d[idx],role=role,choices=len(choices),n_inner=len(inner))


def bind(x,a,block):
    use=interior(a,x) if getattr(a,block)<len(x) else np.ones(len(x),bool)
    assert use.sum()==getattr(a,block)
    anchor=np.flatnonzero(use)[0]
    ref=references(a,Field(x.iloc[anchor]))
    shape=len(x),len(ref["row"])
    return dict(**ref,anchor=anchor,inside=use,flux=np.full(shape,np.nan),
                error=np.full(shape,np.nan),code=np.ones(shape,"u1"),
                shift=np.full((len(x),3),np.nan),shift_n=np.zeros(len(x),int),
                match=np.full(shape,np.nan))


def align(z,field,i):
    if not z["inside"][i]:
        return
    ref=z["sky"]
    at=ref[z["role"]=="cal"]
    shift=np.zeros(3)
    for tolerance in [.25,.12,.08]:
        d,j=field.tree.query(at+shift)
        ok=(d*ARC<tolerance)&(field.code[j]==0)
        if ok.sum()<12:
            z["code"][i]=6
            return
        shift=np.median(field.sky[j[ok]]-at[ok],axis=0)
    z["shift"][i]=shift
    z["shift_n"][i]=ok.sum()
    d,j=field.tree.query(ref+shift,k=2)
    d*=ARC
    r=j[:,0]
    duplicate=np.bincount(r[d[:,0]<=.08],minlength=len(field.sky))[r]>1
    z["code"][i]=np.select([d[:,0]>.08,(d[:,1]<=.08)|duplicate],
                           [2,3],default=field.code[r].astype(int))
    z["match"][i]=d[:,0]
    good=z["code"][i]==0
    z["flux"][i,good]=field.flux[r[good]]
    z["error"][i,good]=field.err[r[good]]


def calibrate(z):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        mag=-2.5*np.log10(z["flux"])
        rep=np.isfinite(mag).sum(axis=0)>=.8*z["inside"].sum()
        cal=(z["role"]=="cal")&rep
        m=mag[:,cal]
        zp=np.nanmedian(m-np.nanmedian(m,axis=0),axis=1)
        z["ncal"]=np.isfinite(m).sum(axis=1)
        zp[z["ncal"]<12]=np.nan
        z["zp"]=zp
        z["code"][(z["code"]==0)&~np.isfinite(zp[:,None])]=6
        z["mag"]=mag-zp[:,None]
        z["mag"]-=np.nanmedian(z["mag"],axis=0)
        z["err"]=2.5/np.log(10)*z["error"]/z["flux"]


def path(k,block):
    return SERIES/(block+"-"+k+".npz")


def reduce(x,sca,block):
    t=zone(sca,block)
    if not len(t):
        return
    x=x[(x.sca==sca)&(x.date==block)].sort_values("step")
    frames=list(x.itertuples())
    if not all(dest(v).exists() for v in frames):
        print("incomplete",block,sca,flush=True)
        return
    sources={a.id:bind(x,a,block) for a in t.itertuples()}
    audit=[]
    for i,v in enumerate(frames):
        field=Field(v)
        audit.append(dict(name=v.fileSetName,n=field.n,retained=len(field.row),sha256=field.digest))
        for z in sources.values():
            align(z,field,i)
    times=pd.to_datetime(x.exposure_start_time,format="ISO8601")
    for k,z in sources.items():
        calibrate(z)
        z["time"]=(times-times.iloc[0]).dt.total_seconds().to_numpy()/86400
        z["first"]=str(times.iloc[0])
        np.savez(path(k,block),**z)
    pd.DataFrame(audit).to_csv(SERIES/f"{block}-{sca}.csv",index=False,lineterminator="\n")
    print("reduced",block,sca,len(t),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("block",choices=["early","late"])
    p.add_argument("--sca",nargs="+",type=int,default=list(range(1,19)))
    args=p.parse_args()
    SERIES.mkdir(parents=True,exist_ok=True)
    v=visits()
    for sca in args.sca:
        reduce(v,sca,args.block)
