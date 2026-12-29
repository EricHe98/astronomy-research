"""Post-validation experiment with the real extended Webb F150W scene."""
import json
import numpy as np
from scipy.ndimage import gaussian_filter,map_coordinates
from inventory import HERE,POS,save
from images import load
from measure import prepare,wfi_fit,aperture
from compare import rounded


def resample(frame,webb,scene,width):
    """Smooth the Webb mosaic and integrate on an 8 x 8 WFI subpixel grid."""
    d,e,x,y,s,T,_ = frame
    _,_,u,v,step,M,_ = webb
    # x,y of the lens in the Webb stamp
    origin = -np.array([u[0,0],v[0,0]])@M
    select = np.hypot(x,y)<1.3
    xy = np.stack([x[select],y[select]],axis=1)
    z = (np.arange(8)+.5)/8-.5
    offsets = np.stack(np.meshgrid(z,z),axis=-1).reshape(-1,2)@np.linalg.inv(T)
    sample = origin+(xy[:,None,:]+offsets)@M
    stamp = gaussian_filter(np.nan_to_num(scene),width/step)
    out = np.full_like(d,np.nan)
    out[select] = map_coordinates(stamp,sample.transpose(2,0,1)[::-1],order=3).mean(1)
    out[~np.isfinite(d)] = np.nan
    return np.asarray(wfi_fit((out,e,x,y,s,T,None))["flux"])[1:3]


def run():
    m, = [r for r in json.loads((HERE/"webb1.json").read_text()) if r["band"]=="F150W"]
    webb = prepare(*load(m))
    d,err,x,y,s,matrix,cent = webb
    b,c = [aperture(webb,p)["flux"] for p in POS[1:3]]
    frames = [prepare(*load(m)) for g in ("roman1","roman2")
              for m in json.loads((HERE/(g+".json")).read_text()) if m["band"]=="F158"]
    out = []
    for width in (.045,.060,.080):
        reference = np.array([resample(f,webb,d,width) for f in frames])
        trial = []
        for fwhm in (.05,.07,.09):
            # Change the local *aperture* ratio to 0.46, leaving the measured
            # foreground and ring in place. This is a perturbation experiment.
            model = np.exp(-4*np.log(2)*((x-POS[2,0])**2+(y-POS[2,1])**2)/fwhm**2)
            signal = aperture((model,*webb[1:]),POS[2])["flux"]
            scene = d-(c-.46*b)*model/signal
            check = [aperture((scene,*webb[1:]),p)["flux"] for p in POS[1:3]]
            assert abs(check[1]/check[0]-.46)<1e-6
            test = np.array([resample(f,webb,scene,width) for f in frames])
            ratios = test[:,1]/test[:,0]
            trial.append(dict(fwhm=fwhm,mean_ratio=test[:,1].sum()/test[:,0].sum(),
                              span=[ratios.min(),ratios.max()]))
        ratios = reference[:,1]/reference[:,0]
        out.append(dict(blur_sigma=width,mean_ratio=reference[:,1].sum()/reference[:,0].sum(),
                        span=[ratios.min(),ratios.max()],perturbed=trial))
    return rounded(dict(n=len(frames),input_ratio=c/b,experiments=out))


if __name__=="__main__":
    out = run()
    save(HERE/"forward.json",out)
    print(out)
