"""Register Roman detector samples to faint compact sources common to both Webb bands."""
import sys
import numpy as np
from scipy.ndimage import gaussian_filter,maximum_filter
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from images import native,load,HERE,save

BANDS = {"F158":"F162M","F213":"F212N"}


def east_north(meta,pixel):
    p = native(meta,0,0)
    inv = np.linalg.inv(native(meta,[1,0],[0,1])-p)
    pos = (np.asarray(pixel)-p)@inv
    for _ in range(3):
        pos += (pixel-native(meta,*pos.T))@inv
    return pos


def candidates(band):
    r,planes = load(band,"NIRCAM")
    a = np.nan_to_num(planes["data"])
    h = gaussian_filter(a,1.25)-gaussian_filter(a,5.)
    y,x = np.where((h==maximum_filter(h,11))&(h>12)&(h<1400))
    pos = east_north(r,np.column_stack([x,y]))
    return r,planes,pos[np.max(abs(pos),axis=1)<38]


def fit(meta,planes,position):
    # Fit a compact Gaussian and a tilted background, rejecting masked cores.
    is_webb = meta["detector"]=="NIRCAM"
    x0,y0 = native(meta,*position)
    x,y = np.rint([x0,y0]).astype(int)
    if min(x,y)<6 or max(x,y)>=meta["side"]-6:
        return
    dy,dx = np.mgrid[-5:6,-5:6]
    u,v = dx+x-x0,dy+y-y0
    z = planes["data"][y+dy,x+dx].astype(float)
    good = np.isfinite(z)
    if not is_webb:
        good &= (planes["dq"][y+dy,x+dx]&3)==0
    if good.sum()<70 or not good[5,5]:
        return
    u,v,z = u[good],v[good],z[good]
    bg = np.median(z)
    a = np.max(z[np.hypot(u,v)<2.])-bg
    if a<3:
        return
    def residual(p):
        du,dv,h,s,b,gx,gy = p
        return h*np.exp(-((u-du)**2+(v-dv)**2)/(2*s*s))+b+gx*u+gy*v-z
    result = least_squares(residual,[0,0,a,1.,bg,0,0],loss="soft_l1",f_scale=max(.5,a*.04),
                bounds=([-2,-2,0,.38,-np.inf,-np.inf,-np.inf],[2,2,5*a,2.7,np.inf,np.inf,np.inf]))
    du,dv,h,s,b,gx,gy = result.x
    sigma = np.median(abs(result.fun))*1.4826
    core = np.hypot(u-du,v-dv)<1.6
    if not result.success or core.sum()<6 or h<max(5.,9*sigma) or np.std(result.fun[core])>.24*h:
        return
    if not (.53<s<1.65 if is_webb else .48<s<1.42):
        return
    center = east_north(meta,np.array([x0+du,y0+dv]))
    return dict(center=center.tolist(),height=h,sigma=s,resid=sigma)


def refs():
    r,a,p = candidates("F162M")
    s,b,q = candidates("F212N")
    distances,index = cKDTree(q).query(p)
    result = []
    for j in np.where(distances<.08)[0]:
        first,second = fit(r,a,p[j]),fit(s,b,q[index[j]])
        if not first or not second:
            continue
        sep = np.linalg.norm(np.subtract(first["center"],second["center"]))
        if sep<=.045:
            result.append(dict(F162M=first,F212N=second))
    return result


def estimate(meta,planes,stars):
    key = BANDS[meta["band"]]
    rows = []
    for i,star in enumerate(stars):
        pos = star[key]["center"]
        matched = fit(meta,planes,pos)
        if matched:
            delta = np.subtract(matched["center"],pos)
            rows.append(dict(index=i,delta=delta.tolist(),**matched))
    if len(rows)<3:
        raise ValueError("Too few measurable reference stars")
    diff = np.array([r["delta"] for r in rows])
    med = np.median(diff,axis=0)
    keep = np.linalg.norm(diff-med,axis=1)<.06
    if keep.sum()<3:
        raise ValueError("Too few consistent reference stars")
    shift = np.median(diff[keep],axis=0)
    scatter = np.linalg.norm(diff[keep]-shift,axis=1)
    deleted = [np.median(np.delete(diff[keep],j,axis=0),axis=0) for j in range(keep.sum())]
    print(meta["band"],len(rows),int(keep.sum()),"shift",np.round(shift,4),
          "median/worst",np.round([np.median(scatter),max(scatter)],4),flush=True)
    for r,k in zip(rows,keep):
        r["use"] = bool(k)
        print(r["index"],np.round(r["center"],2),np.round(1000*np.array(r["delta"]),1),k)
    return dict(matches=rows,shift=shift.tolist(),median=np.median(scatter),worst=max(scatter),
                delete_max=np.max(np.linalg.norm(deleted-shift,axis=1)))


if __name__=="__main__":
    det = sys.argv[1]
    if det=="WFI18":
        stars = refs()
        save(HERE/"stars.json",stars)
    else:
        import json
        stars = json.loads((HERE/"stars.json").read_text())
    print("Webb candidates",len(stars))
    results = {k:estimate(*load(k,det),stars) for k in BANDS}
    save(HERE/("registration_"+det+".json"),results)
