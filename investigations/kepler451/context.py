"""Field audit after inspection of the first context image. No F158 target data."""
from hashlib import sha256
import json
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter,maximum_filter
from preflight import HERE,CACHE,save
from roman_frames import RomanImage


def inspect_cache():
    info=json.loads((HERE/"field.json").read_text())
    with np.load(CACHE/"field.npz") as g:
        a,q=g["data"],g["dq"]
    smooth=gaussian_filter(np.where((q&3)==0,a,1.55),1.7)
    y,x=np.where((smooth==maximum_filter(smooth,15))&(smooth>2))
    order=np.argsort(-smooth[y,x])
    assert len(order)==4
    # Peaks in a single already-open frame, including the field edge. No source claim.
    first=RomanImage(info["file"],1043)
    try:
        ra,dec=first.meta["wcs"](x[order]+info["x0"],y[order]+info["y0"])
    finally:
        first.close()
    return np.array(ra),np.array(dec)


def main():
    pos=CACHE/"context_coords.npz"
    if not pos.exists():
        ra,dec=inspect_cache()
        np.savez(pos,ra=ra,dec=dec)
    with np.load(pos) as g:
        ra,dec=g["ra"],g["dec"]
    Y,X=np.indices((179,179))
    out=[]
    files=[]
    for b,k in [("F213",4),("F213",1),("F184",1),("F184",4)]:
        headers=json.loads((HERE/(b+"_target_files.json")).read_text())
        r=next(z for z in headers if z["block"]==k)
        key=r["file"]
        path=CACHE/("field-"+key+".npz")
        if not path.exists():
            im=RomanImage(key,1043)
            try:
                x,y=im.meta["wcs"].invert(ra,dec,with_bounding_box=False)
                if b=="F213" and k==4:
                    with np.load(CACHE/"field.npz") as f:
                        x0,y0=int(f["x0"]),int(f["y0"])
                        a,q=f["data"],f["dq"]
                else:
                    x0,y0=int(round(x[0]))-78,int(round(y[0]))-59
                    a=im.patch("data",x0,y0,179)
                    q=im.patch("dq",x0,y0,179)
                np.savez_compressed(path,x=x-x0,y=y-y0,x0=x0,y0=y0,a=a,q=q)
            finally:
                im.close()
        with np.load(path) as f:
            a,q,x,y=f["a"],f["q"],f["x"],f["y"]
            files.append(dict(file=key,x0=int(f["x0"]),y0=int(f["y0"]),
                    data_sha=sha256(a.tobytes()).hexdigest(),dq_sha=sha256(q.tobytes()).hexdigest()))
        good=(q&3)==0
        for i,(u,v) in enumerate(zip(x,y)):
            rad=np.hypot(X-u,Y-v)
            sky=good&(rad>8)&(rad<12)
            ap=good&(rad<5)
            back=np.median(a[sky])
            flux=(a[ap]-back).sum()
            out.append(dict(file=key,band=b,block=k,peak=i+1,ra=ra[i],dec=dec[i],x=u,y=v,
                    aperture_pixels=ap.sum(),lost=((rad<5)&~good).sum(),sky=back,net=flux,
                    sky_mad=1.4826*np.median(abs(a[sky]-back))))
    t=pd.DataFrame(out)
    save(t,"context")
    save(pd.DataFrame(files),"context_files")
    print(t[["band","block","peak","ra","dec","aperture_pixels","lost","net"]].round(6).to_string(index=False))


if __name__=="__main__":
    main()
