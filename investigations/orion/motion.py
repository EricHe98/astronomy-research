"""Forward-project the 2022 Webb morphology onto usable, native Roman pixels."""
from functools import lru_cache
import json
import sys
import numpy as np
from scipy.ndimage import gaussian_filter,map_coordinates,maximum_filter
from scipy.optimize import minimize
from images import load,native,HERE,save
from registration import east_north,BANDS
from prior import prior

# Approximate 2022 local maxima in the two Webb templates. The high-velocity
# knot is matched morphologically with Fig. 8 in Bally et al., not chosen
# as the nearest pixel to a propagated coordinate in their Table 2.
POINTS = {"molecular":[.27,-.43],"iron":[-1.43,4.15]}
MATCH = {"molecular":"F213","iron":"F158"}


@lru_cache(maxsize=4)
def stamp(band,det):
    return load(band,det)


def setup(key,det):
    band = MATCH[key]
    sky = np.asarray(POINTS[key])
    pred = np.asarray(prior(key)["expected_motion"])
    return field_state(band,det,sky,pred)


def field_state(band,det,sky,pred):
    path = ("wide_" if band=="F146" else "registration_")+det+".json"
    shift = np.array(json.loads((HERE/path).read_text())[band]["shift"])
    w,web = stamp(BANDS[band],"NIRCAM")
    r,roman = stamp(band,det)
    cx,cy = np.rint(native(r,*(sky+pred+shift))).astype(int)
    y,x = np.mgrid[-13:14,-13:14]
    x += cx
    y += cy
    good = ((roman["dq"][y,x]&3)==0)&np.isfinite(roman["data"][y,x])
    x,y = x[good],y[good]
    en = east_north(r,np.column_stack([x,y]))-shift
    rel = en-(sky+pred)
    flux = roman["data"][y,x].astype(float)
    wx,wy = np.rint(native(w,*sky)).astype(int)
    sub = web["data"][wy-120:wy+121,wx-120:wx+121].astype(float)
    if not np.isfinite(sub[95:146,95:146]).all():
        raise ValueError("Webb mask crosses central template")
    # Local sky-to-pixel Jacobian on the Webb mosaic. Verify the
    # linearization independently of the projected displacement.
    origin = native(w,*sky)-[wx-120,wy-120]
    mat = native(w,*(sky+np.eye(2)).T)-native(w,*sky)
    err = np.max(abs(native(w,*en.T)-native(w,*sky)-(en-sky)@mat))
    assert err<.001
    return dict(rel=rel,flux=flux,en=en,sky=sky,pred=pred,sub=sub,origin=origin,mat=mat,band=band)


def projector(state,radius=.6,blur=.087,degree=1):
    rel = state["rel"]
    keep = np.linalg.norm(rel,axis=1)<radius
    x,y = rel[keep].T/radius
    cols = [np.ones(len(x)),x,y]
    if degree==2:
        cols.extend([x*x,x*y,y*y])
    q = np.linalg.qr(np.column_stack(cols))[0]
    def detrend(z):
        return z-(z@q)@q.T
    flux = state["flux"][keep]
    data = detrend(flux)
    good = np.isfinite(state["sub"])
    weight = gaussian_filter(good.astype(float),blur/.03123)
    patch = gaussian_filter(np.where(good,state["sub"],0.),blur/.03123)/np.maximum(weight,.01)
    patch[weight<.97] = np.nan
    coords = state["origin"]+(state["en"][keep]-state["sky"])@state["mat"]
    def forward(vec):
        pixels = coords-np.asarray(vec)[...,None,:]@state["mat"]
        return map_coordinates(patch,np.moveaxis(pixels[...,::-1],-1,0),order=1,cval=np.nan)
    def score(vec,obs=data):
        signal = detrend(forward(vec))
        a = np.sum(signal*obs,axis=-1)
        rho = a/np.maximum(1.e-12,np.linalg.norm(signal,axis=-1)*np.linalg.norm(obs))
        return np.where(np.isfinite(rho),rho,-2.)
    return dict(score=score,forward=forward,detrend=detrend,obs=data,flux=flux,mask=keep)


def search(proj,pred):
    score = proj["score"]
    trial = np.linspace(-.85,.85,35)
    x,y = np.meshgrid(trial,trial)
    vec = np.stack([x,y],axis=2)
    z = score(vec)
    candidates = np.argwhere((z==maximum_filter(z,5))&(z> -1))
    order = sorted(candidates,key=lambda j:-z[tuple(j)])
    peaks = []
    for i in order[:5]:
        init = vec[tuple(i)]
        r = minimize(lambda v:-score(v),init,method="Nelder-Mead",
                     bounds=[(-.86,.86),(-.86,.86)],options={"xatol":1.e-5})
        if not r.success:
            continue
        if all(np.linalg.norm(np.subtract(q["offset"],r.x))>.08 for q in peaks):
            peaks.append(dict(offset=r.x.tolist(),correlation=-r.fun))
    peaks.sort(key=lambda p:-p["correlation"])
    best = peaks[0]
    model = proj["detrend"](proj["forward"](best["offset"]))
    amp = (model@proj["obs"])/(model@model)
    residual = proj["obs"]-amp*model
    return dict(pixels=int(proj["mask"].sum()),stationary=float(score(np.zeros(2))),
                predicted=float(score(pred)),peaks=peaks,amp=amp,rms=float(np.std(residual)))


def run(det):
    result = {}
    for key in POINTS:
        state = setup(key,det)
        rows = []
        for radius in (.46,.60,.76):
            for degree in (1,2):
                for blur in (.067,.087,.107):
                    test = search(projector(state,radius,blur,degree),state["pred"])
                    rows.append(dict(radius=radius,blur=blur,degree=degree,**test))
                    if blur==.087:
                        print(key,radius,degree,test["pixels"],np.round(test["peaks"][0]["offset"],3),
                            np.round([test["stationary"],test["predicted"],test["peaks"][0]["correlation"]],3),
                            round(test["amp"],3),flush=True)
        result[key] = rows
    save(HERE/("motion_"+det+".json"),result)


if __name__=="__main__":
    run(sys.argv[1])
