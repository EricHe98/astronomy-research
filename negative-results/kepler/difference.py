"""Extract per-event missing light and fit a common relative position across rolls."""
import argparse
import csv
import hashlib
import json
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from scipy.spatial import Delaunay

from footprints import CACHE, OUT, save
from kepler_files import PAIRS, HALVES

AX = np.linspace(-4,4,81)
GRID = np.stack(np.meshgrid(AX,AX),axis=-1).reshape(-1,2)
STEP = .1
BOOT = 2500
FLOOR = .05


def scatter(x):
    return 1.4826*np.median(np.abs(x-np.median(x,axis=0)),axis=0)


def response(meta,head,x,y):
    """Interpolate five gridded PRFs in detector position and sample subpixels."""
    guess = np.array([head["CRPIX1"],head["CRPIX2"]])-1
    origin = np.array([head["CRVAL1P"],head["CRVAL2P"]])
    transform = np.array([[head["CDELT"+str(i)]*head[f"PC{i}_{j}"]*3600
                           for j in (1,2)] for i in (1,2)])
    if not np.allclose(transform.T@transform,np.eye(2)*3.98**2,atol=.4):
        raise ValueError("Check Kepler sky geometry")
    with fits.open(CACHE/meta["prf"]) as h:
        loc = np.array([[z.header["CRVAL1P"],z.header["CRVAL2P"]] for z in h[1:]])
        tri = Delaunay(loc)
        coord = guess+origin
        cell = tri.find_simplex(coord)
        if cell<0:
            raise ValueError("Outside interpolation grid")
        slope = tri.transform[cell]
        uv = slope[:2]@(coord-slope[2])
        weights = np.r_[uv,1-uv.sum()]
        img = sum(w*h[int(i)+1].data for i,w in zip(tri.simplices[cell],weights))
        spacing = h[1].header["CDELT1P"]
    spline = spline_filter(img)
    mid = (np.array(img.shape)-1)*.5

    def model(p):
        # Pixel center minus source position, sampled on the PRF image grid.
        dx,dy = np.moveaxis(np.asarray(p),-1,0)
        coords = [mid[0]+(y-dy[...,None])/spacing,mid[1]+(x-dx[...,None])/spacing]
        return map_coordinates(spline,coords,order=3,prefilter=False)

    return guess,transform,model


def phases(t,e):
    period = float(e["koi_period"])
    return ((t-float(e["koi_time0bk"])+period*.5)%period-period*.5)/(float(e["koi_duration"])/24)


def quarter(meta,eph):
    with fits.open(CACHE/meta["name"]) as h:
        a = h[1].data
        good = (a["QUALITY"]==0)&np.isfinite(a["TIME"]+a["POS_CORR1"]+a["POS_CORR2"])
        pixels = (h[2].data>0)&np.all(np.isfinite(a["FLUX"][good]),axis=0)
        y,x = np.nonzero(pixels)
        head = h[2].header
        t = a["TIME"][good].astype(float)
        pos = np.stack([a[f"POS_CORR{k}"][good] for k in (1,2)],axis=1).astype(float)
        flux = a["FLUX"][good][:,pixels].astype(float)
        err = np.nanmedian(a["FLUX_ERR"][good][:,pixels],axis=0)
    if len(t)<100 or len(x)<7:
        raise ValueError("Too few good cadences or pixels")
    folded = {k:phases(t,e) for k,e in eph.items()}
    outside = np.all([np.abs(v)>.75 for v in folded.values()],axis=0)
    pairs = (np.diff(t)<.022)&outside[1:]&outside[:-1]
    dp = np.diff(pos,axis=0)[pairs]
    df = np.diff(flux,axis=0)[pairs]
    keep = np.all(np.abs(dp)<.025,axis=1)
    for _ in range(3):
        beta = np.linalg.lstsq(dp[keep],df[keep],rcond=None)[0]
        resid = df-dp@beta
        sigma = np.maximum(scatter(resid)/np.sqrt(2),err)
        keep &= np.median(np.abs(resid)/sigma,axis=1)<2.5
    corrected = flux-(pos-np.median(pos,axis=0))@beta
    mean = np.median(flux[outside],axis=0)
    guess,transform,model = response(meta,head,x,y)
    scale = np.sum(mean)
    result = least_squares(lambda p:(model(p[:2])*scale*p[2]+p[3]-mean)/sigma,
                           np.r_[guess,1.,0.],bounds=(np.r_[guess-1.5,.1,-np.inf],
                                                     np.r_[guess+1.5,2.,np.inf]))
    if not result.success or not np.isfinite(sigma).all() or np.any(sigma<=0):
        raise ValueError("Invalid reference")
    origin = result.x[:2]
    norm = scale*result.x[2]*1e-6
    refs = dict(q=meta["q"],season=meta["season"],pixels=len(x),cadences=len(t),
                east_north_reference=(transform@(origin-guess)).tolist(),scale=norm*1e6,
                residual_fraction=float(np.linalg.norm(result.fun*sigma)/np.linalg.norm(mean)))
    def pattern(grid):
        return model(origin+np.asarray(grid)@np.linalg.inv(transform).T)*norm/sigma
    return dict(refs=refs,t=t,flux=corrected,sigma=sigma,folded=folded,pattern=pattern,
                mean=mean,beta=beta,transform=transform,pos=pos,
                outside=outside,ephemeris=eph,raw=flux)


def events(block,index,phase=0,window=(.4,.8,2.),raw=False):
    """Use sideband means with time weights that exactly remove a local line."""
    t = block["t"]
    flux = block["raw" if raw else "flux"]
    e = block["ephemeris"][index]
    duration = float(e["koi_duration"])/24
    period = float(e["koi_period"])
    epoch = float(e["koi_time0bk"])+phase*period
    eligible = np.ones(len(t),dtype=bool)
    for i,ph in block["folded"].items():
        if i!=index or phase!=0:
            eligible &= np.abs(ph)>.75
    start = int(np.ceil((t[0]-epoch)/period))
    end = int(np.floor((t[-1]-epoch)/period))
    values,weights,ids = [],[],[]
    inner,near,far = window
    for j in range(start,end+1):
        center = epoch+j*period
        z = (t-center)/duration
        on = (np.abs(z)<=inner)&eligible
        left = (z>=-far)&(z<=-near)&eligible
        right = (z<=far)&(z>=near)&eligible
        if min(on.sum(),left.sum(),right.sum())<2 or on.sum()<.4*duration/block.get("cadence",.020434):
            continue
        w = (z[right].mean()-z[on].mean())/(z[right].mean()-z[left].mean())
        diff = w*flux[left].mean(0)+(1-w)*flux[right].mean(0)-flux[on].mean(0)
        var = w*w/left.sum()+(1-w)**2/right.sum()+1/on.sum()
        values.append(diff/block["sigma"])
        weights.append(1/var)
        ids.append(j)
    return np.array(values).reshape(-1,flux.shape[1]),np.array(weights),ids


def parabolic(n,d):
    """Quadratic expansion of the profiled matched filter peak in two sky dimensions."""
    s = n/np.sqrt(d)
    x = (s[...,5]-s[...,3])/2
    y = (s[...,7]-s[...,1])/2
    xx = 2*s[...,4]-s[...,3]-s[...,5]
    yy = 2*s[...,4]-s[...,1]-s[...,7]
    xy = (s[...,6]+s[...,2]-s[...,8]-s[...,0])/4
    det = xx*yy-xy**2
    if np.any(det<=0) or np.any(xx<=0):
        raise ValueError("Non-concave local peak")
    return STEP*np.stack([yy*x-xy*y,xx*y-xy*x],axis=-1)/det[...,None]


def fit(groups,rng):
    # Unit-depth templates in whitened pixels share one depth for the whole half.
    ns = sum((v*w[:,None]).sum(0)@p.T for q,p,v,w,ids in groups)
    ds = sum(w.sum()*np.sum(p*p,axis=1) for q,p,v,w,ids in groups)
    score = ns/np.sqrt(ds)
    peak = int(np.argmax(score))
    y,x = divmod(peak,len(AX))
    if min(x,y,len(AX)-1-x,len(AX)-1-y)<1:
        raise ValueError("Position at boundary")
    near = np.array([peak+j*len(AX)+i for j in (-1,0,1) for i in (-1,0,1)])
    point = GRID[peak]+parabolic(ns[near],ds[near])
    # Bootstrap events within quarters. A separate deletion test measures roll sensitivity.
    simulations = np.zeros((BOOT,9))
    dropped = {}
    events_by_q = {}
    for q,p,v,w,ids in groups:
        n = (v*w[:,None])@p[near].T
        m = rng.multinomial(len(w),np.full(len(w),1/len(w)),size=BOOT)
        d = np.sum(p[near]**2,axis=1)
        simulations += m@n-((m@w)-w.sum())[:,None]*(.5*ns[near]*d/ds[near])
        dn = ns[near]-n.sum(0)
        dd = ds[near]-w.sum()*d
        dropped[q] = (GRID[peak]+parabolic(dn,dd)).tolist()
        events_by_q[q] = ids
    # Linearize the score gradient about its maximum. Keep its curvature fixed
    # so a noisy bootstrap replicate cannot choose an unrelated local optimum.
    s = ns[near]/np.sqrt(ds[near])
    mat = np.array([[2*s[4]-s[3]-s[5],(s[6]+s[2]-s[8]-s[0])/4],
                    [(s[6]+s[2]-s[8]-s[0])/4,2*s[4]-s[1]-s[7]]])
    changes = (simulations-ns[near])/np.sqrt(ds[near])
    gradient = np.stack([changes[:,5]-changes[:,3],changes[:,7]-changes[:,1]],axis=1)/2
    draws = STEP*gradient@np.linalg.inv(mat)
    stats = dict(position=point.tolist(),bootstrap_cov=np.cov(draws.T).tolist(),snr=float(score[peak]),
                 depth_ppm=ns[peak]/ds[peak],n=sum(map(len,events_by_q.values())),events=events_by_q,
                 deleted=dropped)
    return stats


def compare(sigs,i,j,vector):
    a,b = sigs[i],sigs[j]
    delta = np.subtract(a["position"],b["position"])
    cov = np.add(a["bootstrap_cov"],b["bootstrap_cov"])
    sep = np.linalg.norm(vector)
    east,north = vector/sep
    proj = np.array([[east,north],[-north,east]])
    off = proj@delta
    noise = np.diag(proj@cov@proj.T)
    deletions = [proj@np.subtract(a["deleted"].get(q,a["position"]),b["deleted"].get(q,b["position"]))
                 for q in sorted(set(a["deleted"])|set(b["deleted"]))]
    return dict(pair=[i,j],separation=sep,offset=delta.tolist(),along_cross=off.tolist(),
                scatter=np.sqrt(noise).tolist(),errors=np.sqrt(noise+FLOOR**2).tolist(),
                deletion_range=[np.min(deletions,axis=0).tolist(),np.max(deletions,axis=0).tolist()])


def load(half,only=None):
    meta = json.loads((OUT/f"files_{half}.json").read_text())
    for item in meta["pixels"]+meta["prfs"]:
        if hashlib.sha256((CACHE/item["name"]).read_bytes()).hexdigest()!=item["sha256"]:
            raise ValueError("Unexpected archive version")
    with (CACHE/"dr25.csv").open() as inp:
        rows = list(csv.DictReader(inp))
    geo = json.loads((OUT/"geometry_check.json").read_text())
    for koi in PAIRS:
        if only is not None and koi not in only:
            continue
        fields = [z for z in meta["pixels"] if z["koi"]==koi]
        eph = {int(z["kepoi_name"][-2:]):z for z in rows if z["kepid"]==str(int(fields[0]["kic"]))}
        yield koi,np.array(geo[str(koi)]["vector2011"]),[quarter(z,eph) for z in fields]


def main(half):
    output = {}
    for koi,vector,blocks in load(half):
        indexes = sorted(set(i for pair in PAIRS[koi] for i in pair))
        groups = {i:[] for i in indexes}
        for block in blocks:
            templates = block["pattern"](GRID)
            for i in indexes:
                v,w,ids = events(block,i)
                if len(w):
                    groups[i].append((block["refs"]["q"],templates,v,w,ids))
        sigs = {i:fit(groups[i],np.random.default_rng(koi*100+i)) for i in indexes}
        comparisons = [compare(sigs,i,j,vector) for i,j in PAIRS[koi]]
        output[koi] = dict(quarters=[b["refs"] for b in blocks],signals=sigs,comparisons=comparisons)
        print(koi,[(i,z["n"],round(z["snr"],1),np.round(z["position"],3).tolist()) for i,z in sigs.items()],flush=True)
        for c in comparisons:
            print(c["pair"],np.round(c["along_cross"],3),np.round(c["errors"],3),np.round(c["deletion_range"],3).ravel(),flush=True)
    save(OUT/f"results_{half}.json",output)


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("half",choices=HALVES)
    main(cli.parse_args().half)
