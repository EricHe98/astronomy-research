"""Check projected binary geometry in individual Roman exposures without Kepler photometry."""
import hashlib
import json
import numpy as np
from scipy.ndimage import label
from scipy.optimize import least_squares
from footprints import OUT, save
from roman import STAMPS


def position(row, year):
    if not row["pmRA"] or not row["pmDE"]:
        raise ValueError("Need a proper motion")
    return np.array([row["east"],row["north"]])+(year-2016)*np.array(
        [float(row["pmRA"]),float(row["pmDE"])])/1000


def measure(row, predictions):
    with np.load(STAMPS/(row["dataset"]+".npz")) as src:
        for k,sha in row["sha256"].items():
            if hashlib.sha256(src[k].tobytes()).hexdigest()!=sha:
                raise ValueError("Changed input pixels")
        dq,flux = src["dq"],src["data"]
    yy,xx = np.indices(flux.shape)
    grid = (np.stack([xx,yy],axis=-1)-row["nominal"])@np.array(row["jac"]).T
    labels,count = label((dq&2)>0)
    islands = [grid[labels==i] for i in range(1,count+1) if (labels==i).sum()>=4]
    found = []
    for guess in predictions:
        if not islands:
            found.append(None)
            continue
        points = min(islands,key=lambda z:np.linalg.norm(z.mean(0)-guess))
        offset = np.linalg.norm(points.mean(0)-guess)
        if offset>.6:
            found.append(None)
            continue
        eig,vec = np.linalg.eigh(np.cov(points.T))
        found.append(dict(center=points.mean(0).tolist(),size=len(points),offset=offset,
                          axis=vec[:,-1].tolist(),elongation=np.sqrt(eig[-1]/max(eig[0],1e-5))))
    result = dict(dataset=row["dataset"],koi=row["koi"],masks=found)
    if found[0] is None:
        return result
    center = np.array(found[0]["center"])
    vec = predictions[1]-predictions[0]
    result["gaia2026"] = vec.tolist()
    if found[1] and found[1]["center"]==found[0]["center"]:
        p = abs(np.dot(found[0]["axis"],vec))/np.linalg.norm(vec)
        result["merged_angle_deg"] = np.degrees(np.arccos(np.clip(p,0,1)))
        return result
    if found[1]:
        delta = found[1]["center"]-center
        result["method"] = "mask to mask"
    else:
        # The secondary can be unsaturated. Fit a Gaussian with a sloped
        # background and free amplitude, requiring a compact distinct peak.
        x,y = np.moveaxis(grid-center-vec,-1,0)
        good = (np.hypot(x,y)<.52)&np.isfinite(flux)&((dq&3)==0)
        if good.sum()<25:
            return result
        x,y,d = x[good],y[good],flux[good]
        def residual(v):
            amp,u,w,s,b,g,h = v
            return b+g*x+h*y+amp*np.exp(-((x-u)**2+(y-w)**2)/(2*s*s))-d
        f = least_squares(residual,[np.ptp(d),0,0,.13,np.median(d),0,0],
                          bounds=([0,-.3,-.3,.045,-np.inf,-np.inf,-np.inf],
                                  [np.inf,.3,.3,.26,np.inf,np.inf,np.inf]))
        v = f.x
        result["peak_fit"] = dict(sigma=float(v[3]),contrast=float(v[0]/np.std(f.fun)))
        if not f.success or not .05<v[3]<.24 or v[0]/np.std(f.fun)<5:
            return result
        result["method"] = "mask to peak"
        delta = vec+v[1:3]
    result["difference_arcsec"] = delta.tolist()
    result["residual_arcsec"] = np.linalg.norm(delta-vec)
    return result


def main():
    neighbors = json.loads((OUT/"neighbors.json").read_text())["targets"]
    results = {}
    for row in json.loads((OUT/"roman.json").read_text()):
        koi = row["koi"]
        if koi==2093:
            continue  # No Gaia counterpart to the 2.08 arcsecond imaging entry
        r = next(t for t in neighbors if t["koi"]==koi)
        a,b = sorted(r["gaia"],key=lambda x:float(x["Gmag"]))[:2]
        pred = np.array([position(z,2026.8) for z in (a,b)])
        if koi not in results:
            results[koi] = dict(sources=[a["Source"],b["Source"]],
                                vector2011=(position(b,2011)-position(a,2011)).tolist(),frames=[])
        f = measure(row,pred)
        results[koi]["frames"].append(f)
        print(koi,f.get("method","merged or missing"),np.round(f.get("difference_arcsec",[]),3),
              round(f.get("residual_arcsec",f.get("merged_angle_deg",-1)),3))
    save(OUT/"geometry_check.json",results)


if __name__=="__main__":
    main()
