"""Local sky registration, aperture photometry and lost-light images of two OGLE stars."""
import json
import numpy as np
from scipy.ndimage import maximum_filter, map_coordinates, gaussian_filter
from scipy.optimize import least_squares
from frames import FIELD, load, HERE
from optical import save

STEP = .04
PIX = np.arange(-6,7)
DY,DX = np.meshgrid(PIX,PIX,indexing="ij")
OFF = (np.arange(9)+.5)/9-.5


def peak(im,flag,xy):
    x,y = np.rint(xy).astype(int)
    if min(x,y)<6 or max(x,y)>=len(im)-6:
        return None
    z = im[y-3:y+4,x-3:x+4]
    q = flag[y-3:y+4,x-3:x+4]
    yy,xx = np.mgrid[-3:4,-3:4]
    ok = np.isfinite(z)&((q&3)==0)
    if not np.all(ok[2:5,2:5]):
        return None
    b = np.median(z[ok])
    d = np.where(ok & (np.hypot(xx,yy)<=2.2),z-b,-np.inf)
    j,i = np.unravel_index(np.argmax(d),d.shape)
    if d[j,i]<20:
        return None
    def fun(p):
        a,u,v,s,sky = p
        return (sky+a*np.exp(-((xx-u)**2+(yy-v)**2)/(2*s*s))-z)[ok]
    fit = least_squares(fun,[d[j,i],i-3.,j-3.,.8,b],loss="soft_l1",f_scale=4,
                        bounds=([0,-2.4,-2.4,.35,-100],[2e3,2.4,2.4,1.8,100]))
    a,u,v,s,b = fit.x
    if not fit.success or not .48<s<1.45 or a<28:
        return None
    return np.array([x+u,y+v])


def xy(r,sky):
    return np.asarray(sky)@np.linalg.inv(r["jac"]).T+r["xy"][0]


def en(r,pixel):
    return (np.asarray(pixel)-r["xy"][0])@np.asarray(r["jac"]).T


def locate(first,catalog):
    r,d,q,_ = first
    a = np.array(r["xy"][0])
    west = xy(r,catalog[FIELD[0]]["legacy_offset"])
    b = r["xy"][1]
    points = [peak(d,q,c) for c in [a,west,b]]
    if any(p is None for p in points):
        raise ValueError("Check predicted catalog positions")
    y,x = np.where((maximum_filter(np.nan_to_num(d),7)==d)&(d>55)&(d<370)&((q&3)==0))
    refs = []
    for p in np.column_stack([x,y]):
        if min(p)<16 or max(p)>len(d)-17 or min(np.linalg.norm(p-c) for c in points)<12:
            continue
        v = peak(d,q,p)
        if v is None:
            continue
        xx,yy = p
        s = d[yy-5:yy+6,xx-5:xx+6]
        if np.nanmax(s[np.hypot(DX[1:-1,1:-1],DY[1:-1,1:-1])>=3.0])>.6*d[yy,xx]:
            continue
        refs.append(v)
    return en(r,np.array([*points,*refs]))


def register(batch,sky):
    shifts = []
    for r,d,q,e in batch:
        v = xy(r,sky[3:])
        offsets = []
        for x,y in v:
            i,j = int(np.rint(x)),int(np.rint(y))
            if min(i,j)<4 or max(i,j)>len(d)-5:
                continue
            patch = d[j-3:j+4,i-3:i+4].astype(float)
            bad = (q[j-3:j+4,i-3:i+4]&3)>0
            if bad[2:5,2:5].any():
                continue
            xx,yy = DX[3:-3,3:-3]+i-x,DY[3:-3,3:-3]+j-y
            wt = np.where(bad|~np.isfinite(patch),0.,np.maximum(patch-np.nanmedian(patch),0))
            wt *= np.exp(-.5*(xx**2+yy**2)/1.35**2)
            if wt.sum()>80:
                offsets.append([np.sum(xx*wt)/wt.sum(),np.sum(yy*wt)/wt.sum()])
        if len(offsets)<8:
            raise ValueError("Fewer than eight reference centers")
        shifts.append(np.median(offsets,axis=0)*1.35)
    return np.array(shifts)


def aperture(im,q,pts,radius):
    center = np.rint(pts).astype(int)
    x,y = center.T
    pix = y[:,None,None]+DY,x[:,None,None]+DX
    d = im[pix].astype(float)
    good = ((q[pix]&3)==0)&np.isfinite(d)
    dx = DX-(pts[:,0]-x)[:,None,None]
    dy = DY-(pts[:,1]-y)[:,None,None]
    rr = np.hypot(dx,dy)
    bg = np.nanmedian(np.where(good&(rr>=3.5)&(rr<5.5),d,np.nan),axis=(1,2))
    overlap = sum(((dx+i)**2+(dy+j)**2<=radius**2).astype(float) for i in OFF for j in OFF)/len(OFF)**2
    valid = ~np.any((overlap>.05)&~good,axis=(1,2))
    return np.where(valid,np.where(good,overlap*(d-bg[:,None,None]),0).sum(axis=(1,2)),np.nan)


def phases(batch,entries):
    hjd = np.array([z[0]["hjd"] for z in batch])
    eph = [entries[n]["current"] for n in FIELD]
    return ((hjd-[v["hjd"] for v in eph])/[v["period"] for v in eph]+.5)%1-.5


def difference(batch,shifts,norm,on,off,points,blur=.8):
    # Rotate each image into east and north. Fit the centroid of missing light.
    ny,nx = np.mgrid[-20:21,-20:21]
    grid = np.stack([nx,ny],axis=-1)*STEP+points.mean(axis=0)
    cube = []
    for (r,d,q,_),shift,n in zip(batch,shifts,norm):
        p = xy(r,grid)+shift
        coords = np.moveaxis(p[...,::-1],-1,0)
        good = np.isfinite(d)&((q&3)==0)
        z = map_coordinates(gaussian_filter(np.where(good,d,0.),blur),coords,order=1,mode="nearest")
        weight = map_coordinates(gaussian_filter(good.astype(float),blur),coords,order=1,mode="nearest")
        cube.append(np.where(weight>.97,z/np.maximum(weight,.01)/n,np.nan))
    cube = np.array(cube)
    valid = np.sum(np.isfinite(cube[on]),axis=0)>=on.sum()/2
    valid &= np.sum(np.isfinite(cube[off]),axis=0)>=off.sum()/2
    diff = np.zeros_like(nx,dtype=float)
    diff[valid] = np.nanmedian(cube[off][:,valid],axis=0)-np.nanmedian(cube[on][:,valid],axis=0)
    # Search equal areas around both catalogued locations. The unrestricted
    # early search picked a residual on the edge of a saturated third source.
    search = np.min(np.linalg.norm(grid[:,:,None,:]-points,axis=-1),axis=2)<.26
    seed = np.unravel_index(np.argmax(np.where(valid&search,diff,-np.inf)),nx.shape)
    init = grid[seed]
    ok = valid&(np.linalg.norm(grid-init,axis=2)<.27)
    def fun(p):
        amp,u,v,s,b = p
        return (amp*np.exp(-np.sum((grid-[u,v])**2,axis=2)/(2*s*s))+b-diff)[ok]
    fit = least_squares(fun,[max(diff[seed],.1),*init,.09,0],loss="soft_l1",f_scale=3.,
                        bounds=([0,*(init-.18),.035,-100],[2000,*(init+.18),.22,100]))
    return dict(position=fit.x[1:3].tolist(),sigma=fit.x[3],amplitude=fit.x[0],rms=np.std(fit.fun))


def measure(batch,sky,phase,on,off):
    shifts = register(batch,sky)
    positions = [xy(r,sky)+shift for (r,d,q,e),shift in zip(batch,shifts)]
    if any(np.any((p<7)|(p>193)) for p in positions):
        raise ValueError("Source beyond patch")
    result = dict(n=len(batch),n_on=int(on.sum()),n_off=int(off.sum()),reference_count=len(sky)-3,
                  shifts=shifts.tolist(),positions=sky.tolist(),phase=phase.tolist(),radii={})
    for rad in (1.5,2.1,2.7):
        f = np.array([aperture(d,q,p,rad) for (r,d,q,e),p in zip(batch,positions)])
        present = np.isfinite(f).any(axis=0)
        typical = np.full(f.shape[1],np.nan)
        typical[present] = np.nanmedian(f[:,present],axis=0)
        ref = f[:,3:]/typical[3:]
        norm = np.nanmedian(ref,axis=1)
        corrected = f/norm[:,None]
        def med(mask):
            good = np.sum(np.isfinite(corrected[mask]),axis=0)>=max(3,mask.sum()/2)
            values = np.full(len(sky),np.nan)
            values[good] = np.nanmedian(corrected[mask][:,good],axis=0)
            return values
        high,low = med(off),med(on)
        depth = 1-low/high
        ctl = depth[3:][np.isfinite(depth[3:])]
        t = dict(high=high[:3].tolist(),depth=depth[:3].tolist(),controls=len(ctl),
                 controls_mad=1.4826*np.median(abs(ctl-np.median(ctl))),max_abs=np.max(abs(ctl)),
                 correction=norm.tolist(),light=[[x if np.isfinite(x) else None for x in row]
                                                  for row in corrected[:,:3]])
        if rad==2.1:
            result["image"] = difference(batch,shifts,norm,on,off,sky[:2])
        result["radii"][str(rad)] = t
    return result


if __name__=="__main__":
    catalog = json.loads((HERE/"catalog.json").read_text())["entries"]
    batch = list(load("early"))
    sky = locate(batch[0],catalog)
    ph = phases(batch,catalog)
    test = measure(batch,sky,ph,abs(ph[:,0])<.05,(abs(ph[:,0])>.17)&(abs(ph[:,0])<.34))
    print(test["reference_count"],sky[:3],test["image"],test["n_on"],test["n_off"])
    for k,r in test["radii"].items():
        print(k,np.round(r["high"],1),np.round(r["depth"],3),np.round([r["controls_mad"],r["max_abs"]],3))
    save("field_early.json",test)
