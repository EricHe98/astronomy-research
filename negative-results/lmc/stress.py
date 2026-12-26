"""Spatial and photometric robustness checks for OGLE-LMC-ECL-31706."""
import json
import numpy as np
from scipy.ndimage import map_coordinates
from field import difference,xy,aperture
from frames import HERE,load
from optical import save
from validation import reference


def inject(frame,shift,sky,which,loss,seed):
    """Subtract a measured, shifted stellar core at one coordinate on a real baseline frame."""
    r,d,q,e = frame
    pos = xy(r,sky)+shift
    pts = pos[3:]
    flux = aperture(d,q,pts,2.1)
    donors = np.where(np.isfinite(flux)&(flux>200)&(flux<1200))[0]
    p = pts[donors[seed%len(donors)]]
    dest = pos[which]
    x,y = np.rint(dest).astype(int)
    v,u = np.mgrid[-5:6,-5:6]
    a = u+x-dest[0]
    b = v+y-dest[1]
    stamp = map_coordinates(np.nan_to_num(d),[p[1]+b,p[0]+a],order=1)
    rad = np.hypot(a,b)
    core = np.where(rad<3.,np.maximum(stamp-np.median(stamp[(rad>=3.5)&(rad<5.)]),0),0)
    scale = loss/max(core[rad<=2.1].sum(),1.)
    image = d.copy()
    image[y-5:y+6,x-5:x+6] -= core*scale
    return r,image,q,e


def test():
    b = list(load("extra"))
    v = json.loads((HERE/"extra.json").read_text())
    p = v["primary"]
    sky = reference()
    shifts = np.array(p["shifts"])
    jobs = json.loads((HERE/"selection.json").read_text())["jobs"]
    w = {k:np.array([j["role"]==k for j in jobs]) for k in ("primary","secondary","baseline")}
    norm = np.array(p["radii"]["2.1"]["correction"])
    base = w["baseline"]
    outputs = {}
    rng = np.random.default_rng(31706)
    # True primary and secondary, alternating frames, two levels of smoothing.
    for key in ("primary","secondary"):
        on = w[key]
        checks = []
        for blur in [.5,1.15]:
            for j in range(2):
                half = on.copy()
                half[np.where(on)[0][j::2]] = False
                z = difference(b,shifts,norm,half,base,sky[:2],blur)
                checks.append(dict(blur=blur,half=j,position=z["position"],
                                   offset=float(np.linalg.norm(z["position"]-sky[0]))))
        l = np.asarray(v[key]["radii"]["2.1"]["light"],float)
        draws = []
        for _ in range(1500):
            def draw(mask):
                # Circular blocks of three adjacent exposures in each group.
                g = np.where(mask)[0]
                ix = (rng.integers(0,len(g),size=(len(g)+2)//3)[:,None]+np.arange(3))%len(g)
                z = l[g[ix.ravel()[:len(g)]],:2]
                return np.nanmedian(np.column_stack([z,z.sum(axis=1)]),axis=0)
            draws.append(1-draw(on)/draw(base))
        errs = np.nanpercentile(draws,[2.5,50,97.5],axis=0)
        flux = l[:,:2].sum(axis=1)
        both = 1-np.nanmedian(flux[on])/np.nanmedian(flux[base])
        outputs[key] = dict(split=checks,depth_interval=errs.tolist(),combined=both,
                            ratio=both/v[key]["radii"]["2.1"]["depth"][0])
        print(key,"worst centroid",max(z["offset"] for z in checks),"intervals",np.round(errs,4).T)
    # Rerandomize baseline groups and test both candidates at the same
    # absolute loss. These are overlapping diagnostics rather than trials for a p-value.
    ids = np.where(base)[0]
    delta = .23*p["radii"]["2.1"]["high"][0]
    recoveries = []
    subsets = [b[i] for i in ids]
    for iteration in range(24):
        use = rng.permutation(len(ids))<len(ids)//2
        for which in (0,1):
            trial = [inject(f,shifts[ids[j]],sky,which,delta,iteration*20+j) if use[j] else f
                     for j,f in enumerate(subsets)]
            z = difference(trial,shifts[ids],norm[ids],use,~use,sky[:2])
            d = np.linalg.norm(np.array(z["position"])-sky[:2],axis=1)
            recoveries.append(dict(which=which,error=d[which],nearest=int(np.argmin(d))))
    print("injection count, correct, worst",len(recoveries),sum(v["which"]==v["nearest"] for v in recoveries),
          max(v["error"] for v in recoveries))
    outputs["injections"] = recoveries
    outputs["loss"] = delta
    save("stress.json",outputs)


if __name__=="__main__":
    test()
