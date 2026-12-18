"""Search all angles around each predicted primary. No neighbour coordinates enter the fits."""
from itertools import combinations
import json

import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter
from scipy.optimize import least_squares
from scipy.cluster.hierarchy import fclusterdata

from census import CACHE,HERE,write
from images import path_for

FWHM=np.sqrt(8*np.log(2))


def read(name):
    return pd.read_csv(HERE/(name+".csv"))


def fit_peak(x,y,d,ok,bg,noise):
    yy,xx=np.indices(d.shape)
    u,v=xx-x,yy-y
    m=ok&(abs(u)<=3)&(abs(v)<=3)
    if m.sum()<24:
        return (np.nan,)*6
    scale=d[y,x]-bg
    a,b,z=u[m],v[m],(d[m]-bg)/scale

    def fun(p):
        i,j,w,h,c,s,t=p
        return h*np.exp(-.5*((a-i)**2+(b-j)**2)/w**2)+c+s*a+t*b-z

    f=least_squares(fun,[0,0,.65,1,0,0,0],
        bounds=([-1,-1,.24,0,-2,-1,-1],[1,1,2,4,2,1,1]),
        loss="soft_l1",f_scale=max(.06,noise/scale),max_nfev=80)
    i,j,w,h=f.x[:4]
    return i+x,j+y,w*FWHM,h*scale,float(np.sqrt(np.mean(f.fun**2))),int(f.success)


def measure(path):
    with np.load(path) as f:
        t=json.loads(str(f["entry"]))
        d,q,err=f["data"].astype(float),f["dq"],f["err"]
    key=dict(kepid=t["kepid"],file=t["file"])
    x,y=t["x"],t["y"]
    j=np.array([[t["xx"],t["xy"]],[t["yx"],t["yy"]]])
    yy,xx=np.indices(q.shape)
    rr=np.hypot(xx-x,yy-y)
    sky=np.hypot(j[0,0]*(xx-x)+j[0,1]*(yy-y),j[1,0]*(xx-x)+j[1,1]*(yy-y))
    valid=np.isfinite(d)&((q&3)==0)
    # Record saturated and unusable maxima too. Do not fit a masked centre.
    candidate=np.isfinite(d)&(sky>=.65)&(sky<=3.3)
    mx=maximum_filter(np.where(valid,d,-np.inf),3)
    raw=maximum_filter(np.where(np.isfinite(d),d,-np.inf),3)
    candidate&=np.where(valid,d==mx,d==raw)
    core=(rr<2)
    meta=dict(**key,edge_pix=t["edge_pix"],core_pixels=int(core.sum()),
              core_saturated=int(((q[core]&2)!=0).sum()),core_clean=int(valid[core].sum()),
              usable_pixels=int(np.sum(valid&(sky>=1)&(sky<=2.5))),
              angle_deg=np.degrees(np.arctan2(j[0,1],j[1,1])),utc=t["utc"])
    rows=[]
    for y0,x0 in zip(*np.where(candidate)):
        m=(abs(rr-rr[y0,x0])<=2)&(np.hypot(xx-x0,yy-y0)>3)&valid
        if m.sum()<40:
            continue
        bg=np.median(d[m])
        scat=max(1.4826*np.median(abs(d[m]-bg)),np.nanmedian(err[m]),1.e-6)
        sn=(d[y0,x0]-bg)/scat
        if sn<5:
            continue
        clean=valid[y0,x0]
        fx,fy,w,h,rms,fit=fit_peak(x0,y0,d,valid,bg,scat) if clean else (np.nan,)*6
        east,north=j@np.array([fx-x,fy-y])
        rec=dict(**key,px=x0,py=y0,dq=q[y0,x0],value=d[y0,x0],back=bg,
            noise=scat,contrast=sn,x_fit=fx,y_fit=fy,fwhm=w,height=h,rms=rms,
            fit=fit,east=east,north=north,sep=np.hypot(east,north),
            core3_bad=int(np.sum(~valid&(abs(yy-y0)<=1)&(abs(xx-x0)<=1))))
        rows.append(rec)
    meta["above_five"]=len(rows)
    return rows,meta


def accepted(d,rule):
    base=(d.contrast>=8)&(d.fit==1)&((d.dq&3)==0)
    if rule=="broad":
        return base&d.fwhm.between(.65,3)
    if rule=="strict":
        return base&d.fwhm.between(.8,2.5)&(d.dq==0)&(d.core3_bad==0)
    return base&d.fwhm.between(.8,2.5)


def clusters(peaks,rule):
    out=[]
    for k,p in peaks[accepted(peaks,rule)].groupby("kepid"):
        # Complete linkage prevents chaining consecutive offsets beyond 0.12 arcsec.
        labels=fclusterdata(p[["east","north"]].values,.12,criterion="distance",method="complete") if len(p)>1 else [1]
        for serial,g in p.groupby(np.array(labels)):
            g=g.sort_values("contrast",ascending=False).drop_duplicates("file")
            # A detector product never counts twice. The exposure ID precedes _wfi.
            g=g.drop_duplicates(subset="exposure")
            v=g[["east","north"]].to_numpy()
            e,n=v.mean(axis=0)
            span=max([np.linalg.norm(a-b) for a,b in combinations(v,2)],default=0.)
            det=sorted(set(f.split("_")[2] for f in g.file))
            visits=sorted(set(f[:14] for f in g.file))
            out.append(dict(kepid=k,rule=rule,group=int(serial),n=len(g),east=e,north=n,
                sep=np.hypot(e,n),pa=np.degrees(np.arctan2(e,n))%360,span=span,
                detectors="+".join(det),visits="+".join(visits),diverse=len(det)>1 or len(visits)>1,
                min_contrast=g.contrast.min(),wmin=g.fwhm.min(),wmax=g.fwhm.max(),
                files="+".join(sorted(g.file))))
    return out


if __name__=="__main__":
    peaks,frames=[],[]
    for task in read("requests").to_dict(orient="records"):
        path=path_for(task)
        if not path.exists():
            continue
        hits,meta=measure(path)
        frames.append(meta)
        peaks.extend(hits)
    p=pd.DataFrame(peaks)
    p["exposure"]=p.file.str.split("_wfi").str[0]
    write(p,"peaks")
    write(pd.DataFrame(frames),"quality")
    s=pd.DataFrame([x for rule in ("main","broad","strict") for x in clusters(p,rule)])
    write(s,"sources")
    print("frames",len(frames),"peaks",len(p),"accepted",accepted(p,"main").sum())
    print(s[s.n>=2].groupby("rule").size())
