"""Compare predicted-centre and two independent shoulder stacks for each named target."""
from scipy.ndimage import map_coordinates, gaussian_filter, median_filter
from inputs import np,pd,read,save,CACHE,json
from stamps import path
from lightcurves import med

PITCH = .055
R = 38
Y,X = np.mgrid[-R:R+1,-R:R+1]
E,N = -PITCH*X,PITCH*Y
RAD = np.hypot(E,N)
INNER = RAD<=1.25
RING = (RAD>=.55)&INNER


def reproject(a,allow):
    with np.load(path(a)) as z:
        m = json.loads(str(z["meta"]))
        image,dq,err = z["data"].astype(float),z["dq"],z["err"]
    flags = dq!=0
    if allow:
        flags &= dq!=4
    bad = flags | ~np.isfinite(image+err) | (err<=0)
    if bad.all():
        return np.full_like(E,np.nan)
    image[bad] = med(image[~bad])
    image[bad] = median_filter(image,3)[bad]
    xy = np.einsum("ij,jkl->ikl",np.linalg.inv(m["jac"]),np.stack([E,N]))
    coords = [xy[1]+m["y"],xy[0]+m["x"]]
    z = map_coordinates(image,coords,order=3,cval=np.nan)
    z[map_coordinates(bad.astype(float),coords,order=1,cval=1)>0] = np.nan
    return z-med(z[RAD>1.4])


def blur(x,sigma):
    top = gaussian_filter(np.nan_to_num(x),sigma/PITCH)
    bottom = gaussian_filter(np.isfinite(x).astype(float),sigma/PITCH)
    with np.errstate(divide="ignore",invalid="ignore"):
        out = top/bottom
    out[(bottom<.67)|~np.isfinite(x)] = np.nan
    return out


def stack(cube):
    im = med(cube,axis=0)
    im[2*np.isfinite(cube).sum(axis=0)<len(cube)] = np.nan
    return im


def strongest(im):
    if not np.isfinite(im[INNER]).any():
        return np.nan,np.nan,np.nan,np.nan
    iy,ix = np.unravel_index(np.nanargmax(np.where(INNER,abs(im),np.nan)),im.shape)
    return E[iy,ix],N[iy,ix],im[iy,ix],RAD[iy,ix]


def measure(stacks,sigma):
    before,centre,after = [blur(im,sigma) for im in stacks]
    diff = (before+after)/2-centre
    shoulders = (before-after)/2
    x,y,height,offset = strongest(diff)
    bx,by,bh,bo = strongest(before-centre)
    ax,ay,ah,ao = strongest(after-centre)
    source = diff[R,R]
    other = (np.hypot(E-x,N-y)>.35)&INNER
    rivals = abs(diff[other & np.isfinite(diff)])
    ratio = float(np.max(rivals)/abs(height)) if len(rivals) and height!=0 else np.nan
    mad = 1.4826*med(abs(diff[RING]-med(diff[RING])))
    control = abs(shoulders[R,R])
    valid = np.isfinite(diff[INNER]).mean()
    # A missing central pixel cannot rule out a competing residual at the source.
    passed = (height>0 and offset<=.12 and min(bh,ah)>0 and max(bo,ao)<=.18 and ratio<.75
              and source>5*mad and source>2*control and np.isfinite(source))
    return dict(peak_e=x,peak_n=y,peak=height,radius=offset,before_e=bx,before_n=by,before_peak=bh,
                before_radius=bo,after_e=ax,after_n=ay,after_peak=ah,after_radius=ao,
                rival_ratio=ratio,source=source,ring_mad=mad,shoulder_difference=control,
                fraction=valid,passed=passed),diff,shoulders


def run():
    v = read("image_inventory")
    out = []
    for (visit,name),s in v.groupby(["visit","ogle"]):
        maps = {}
        for allow in [False,True]:
            a = np.stack([reproject(r,allow) for r in s.itertuples()])
            if len(a)==1:
                maps["context_"+str(int(allow))] = a[0]
                continue
            z = s.group.to_numpy()
            st = [stack(a[z==i]) for i in range(3)]
            for sigma in [.10,.15]:
                row,diff,null = measure(st,sigma)
                label = f"{int(allow)}_{int(100*sigma)}"
                maps["field_"+label] = blur((st[0]+st[2])/2,sigma)
                maps["dip_"+label] = diff
                maps["null_"+label] = null
                out.append(dict(visit=visit,ogle=name,id=s.id.iloc[0],frames=len(s),jumps=allow,sigma=sigma,
                                centre_usable=int(np.isfinite(a[:,R,R]).sum()),**row))
        np.savez(CACHE/(name+"-"+visit+"-maps.npz"),**maps)
    t = pd.DataFrame(out)
    save(t,"locations")
    print(t[["ogle","visit","jumps","sigma","peak","radius","rival_ratio","fraction","passed"]].round(3).to_string(index=False))


if __name__=="__main__":
    run()
