"""Common sky registration and difference-image measurement for the control protocol."""
import warnings

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter

STEP = .045  # arcsec
HALF = 160
RADIUS = 1.2
BLUR = 1.05  # native pixels
FLOOR = .05  # arcsec
BANDS = (("faint",8,20),("middle",20,50),("bright",50,150))
AXIS = STEP*np.arange(-HALF,HALF+1)
GRID = np.stack(np.meshgrid(AXIS,AXIS),axis=-1)


def median(a,axis=0):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="All-NaN slice encountered")
        return np.nanmedian(a,axis=axis)


def image_xy(record,offset):
    return np.asarray(offset)@np.linalg.inv(record["jac"]).T+record["xy"]


def norm(v):
    return np.linalg.norm(v,axis=-1)


def tie(record,d,ok,stars):
    """Weighted centroids around independent Gaia coordinates, with edge protection."""
    refs = np.array([[e,n] for _,e,n,mag,good in stars if good])
    if len(refs)<6:
        return None
    pts=image_xy(record,refs)
    inside=np.all((pts>=5)&(pts<=len(d)-6),axis=1)
    refs,pts=refs[inside],pts[inside]
    if len(pts)<6:
        return None
    dx,dy=np.meshgrid(np.arange(-4,5),np.arange(-4,5))
    x,y=np.rint(pts).astype(int).T
    ix=x[:,None,None]+dx
    iy=y[:,None,None]+dy
    plane=d[iy,ix].astype(float)
    valid=ok[iy,ix]
    bg=median(np.where(valid & (np.hypot(dx,dy)>=3),plane,np.nan),axis=(1,2))
    signal=np.where(valid,np.maximum(plane-bg[:,None,None],0),0)
    use=valid[:,3:6,3:6].all(axis=(1,2)) & np.isfinite(bg)
    center=pts.copy()
    for _ in range(4):
        r2=(ix-center[:,0,None,None])**2+(iy-center[:,1,None,None])**2
        w=signal*np.exp(-.5*r2/1.15**2)
        mass=w.sum(axis=(1,2))
        use &= mass>65.
        center=np.column_stack([(w*z).sum(axis=(1,2))/np.maximum(mass,1.) for z in (ix,iy)])
    offsets=(center-pts)@np.array(record["jac"]).T
    use &= norm(offsets)<.16
    if use.sum()<6:
        return None
    # No rejection on the post-fit astrometric scatter.
    shift=np.median(offsets[use],axis=0)
    selected=offsets[use]
    leave=np.stack([np.median(np.delete(selected,j,axis=0),axis=0) for j in range(len(selected))])
    return dict(n=int(use.sum()),shift=shift.tolist(),residual=norm(selected-leave).tolist())


def align(record,planes,stars,blur=BLUR):
    d,q,err=planes
    ok=np.isfinite(d)&np.isfinite(err)&(err>0)&((q&3)==0)
    stars_fit=tie(record,d,ok,stars)
    if stars_fit is None:
        return None,None
    xy=image_xy(record,GRID+stars_fit["shift"])
    coords=np.moveaxis(xy[...,::-1],-1,0)
    sky=np.median(d[ok])
    weight=gaussian_filter(ok.astype(float),blur)
    z=gaussian_filter(np.where(ok,d-sky,0.).astype(float),blur)/np.maximum(weight,.01)
    local=map_coordinates(z,coords,order=3,mode="constant",cval=0.)
    good=map_coordinates(weight,coords,order=1,mode="constant",cval=0.)>.97
    stars_fit["missing"]=float(1.-good.mean())
    return np.where(good,local,np.nan).astype(np.float32),stars_fit


def maxima(im,min_signal=8):
    raw=np.where(np.isfinite(im),im,-np.inf)
    return np.column_stack(np.where((maximum_filter(raw,7)==raw)&(raw>=min_signal)))


def difference(stack,on,ref,quadrant=(1,1)):
    """Reference-only normalization positions. Equal weight per usable exposure."""
    base=median(stack[ref])
    pts=maxima(base,16)
    xy=GRID[tuple(pts.T)]
    select=np.any(xy*np.array(quadrant)<-1.55,axis=1)&(np.max(abs(xy),axis=1)<6.7)&(base[tuple(pts.T)]<150)
    j,i=pts[select].T
    flux=stack[:,j,i]
    typical=median(flux[ref])
    relative=flux/np.where(typical>0,typical,np.nan)
    valid=np.isfinite(relative)
    gains=median(relative,axis=1)
    keep=(valid.sum(axis=1)>=8)&(gains>.85)&(gains<1.15)
    if (ref&keep).sum()<max(4,.7*ref.sum()) or (on&keep).sum()<max(4,.7*on.sum()):
        return None
    corrected=stack/gains[:,None,None]
    def fold(mask):
        wanted=mask&keep
        cube=corrected[wanted]
        good=np.isfinite(cube).sum(axis=0)>=max(4,int(np.ceil(.70*mask.sum())))
        return np.where(good,median(cube),np.nan)
    high,low=fold(ref),fold(on)
    valid=np.isfinite(high)&np.isfinite(low)
    loss=high-low
    return dict(high=high,loss=loss,valid=valid,keep=keep,gains=gains,
                nrefs=valid_count(relative),normalizers=np.column_stack([i,j]))


def valid_count(relative):
    return np.isfinite(relative).sum(axis=1)


def vertex(image,y,x):
    """Local quadratic interpolation. Use the grid point for an invalid neighbourhood."""
    s=image[y-1:y+2,x-1:x+2]
    if s.shape!=(3,3) or not np.isfinite(s).all():
        return GRID[y,x].copy()
    delta=[]
    for row in [s[1,:],s[:,1]]:
        denom=row[0]+row[2]-2*row[1]
        delta.append(.5*(row[0]-row[2])/denom if denom<0 else 0.)
    return GRID[y,x]+STEP*np.clip(delta,-.5,.5)


def sources(base):
    points=maxima(base,2)
    return [(vertex(base,j,i),float(base[j,i])) for j,i in points
            if 1<j<len(base)-2 and 1<i<len(base)-2]


def measure(scene,peaks,centre):
    """Unrestricted search in a fixed sky circle. Record positive and negative extrema."""
    candidates=sorted([(v,pos) for pos,v in peaks if norm(pos-centre)<=RADIUS],key=lambda x:-x[0])
    if not candidates:
        return dict(status="empty")
    flux,bright=candidates[0]
    band=next((key for key,lo,hi in BANDS if lo<=flux<hi),None)
    neighbors=[(v/flux,pos) for v,pos in candidates[1:] if .35<=norm(pos-bright)<=1.2 and v>=.2*flux]
    y,x=np.rint(np.array(centre)[::-1]/STEP).astype(int)+HALF
    cut=np.s_[y-28:y+29,x-28:x+29]
    radius=norm(GRID[cut]-centre)
    circle=radius<=RADIUS
    seen=scene["valid"][cut]&circle
    coverage=seen.sum()/circle.sum()
    out=dict(status="ok",band=band,peak=flux,bright=bright.tolist(),coverage=float(coverage),
             neighbors=[[v,*pos] for v,pos in neighbors])
    if not band:
        out["status"]="outside_brightness"
        return out
    if coverage<.85 or not all(scene["valid"][tuple((np.rint(p[::-1]/STEP).astype(int)+HALF))]
                               for v,p in candidates if v>.2*flux):
        out["status"]="masked"
        return out
    diff=scene["loss"]
    for label,sign in [("loss",1),("gain",-1)]:
        r,c=np.unravel_index(np.argmax(np.where(seen,sign*diff[cut],-np.inf)),circle.shape)
        j,i=r+y-28,c+x-28
        pos=vertex(diff if sign==1 else -diff,j,i)
        dist=norm(pos-bright)
        near=min([float(norm(pt-pos)) for v,pt in neighbors],default=None)
        out[label]=dict(fraction=float(sign*diff[j,i]/flux),position=pos.tolist(),offset=float(dist),
                        closest_alternative=near,displaced=bool(dist>=.35 and near is not None and near<=.10))
    return out
