"""Exploratory checks of chromatic contrast, separate from the temporal test."""
import json
import numpy as np
from scipy.ndimage import gaussian_filter
from inventory import POS,HERE,save
from images import load
from measure import prepare
from compare import get,rounded


def circle(frame,point,radius):
    d,err,x,y,s,matrix,_ = frame
    near = (np.abs(x-point[0])<radius+s)&(np.abs(y-point[1])<radius+s)
    grid = (np.arange(12)+.5)/12-.5
    sub = np.stack(np.meshgrid(grid,grid),axis=-1).reshape(-1,2)@np.linalg.inv(matrix)
    dist = np.hypot(x[near,None]-point[0]+sub[:,0],y[near,None]-point[1]+sub[:,1])
    return d[near]@(dist<radius).mean(1)*s*s*1e15/np.rad2deg(1.)**2/3600**2


def flanks(frame,radius,offset,blur):
    """Subtract neighbouring sectors following the arc on each side of a knot."""
    d,err,x,y,s,matrix,centre = frame
    if blur:
        d = gaussian_filter(d,blur/s)
    smoothed = d,err,x,y,s,matrix,centre
    excess = []
    for p in POS[1:3]:
        a = offset/np.linalg.norm(p)
        ca,sa = np.cos(a),np.sin(a)
        rot = np.array([[ca,-sa],[sa,ca]])
        background = .5*(circle(smoothed,rot@p,radius)+circle(smoothed,rot.T@p,radius))
        excess.append(circle(smoothed,p,radius)-background)
    return excess[1]/excess[0]


def check():
    out = []
    for group in ["webb1","webb2"]:
        a,b = get(group)[-2:]
        assert (a["band"],b["band"])==("F115W","F200W")
        shifted = []
        for key,va in a["variants"].items():
            vb = b["variants"][key]
            # Positive here means B is redder than C in the local excesses.
            diff = 2.5*np.log10(va["ratio"]/vb["ratio"])
            sigma = 2.5/np.log(10)*np.hypot(va["log_err"],vb["log_err"])
            shifted.append(dict(method=key,B_minus_C_mag=diff,formal_error=sigma))
        frames = [prepare(*load(m)) for m in json.loads((HERE/(group+".json")).read_text())[-2:]]
        tests = []
        for radius in (.07,.09,.11):
            for offset in (.20,.24,.28):
                if offset<2*radius:
                    continue
                y = flanks(frames[1],radius,offset,0)
                for blur in (0.,.02,.03):
                    x = flanks(frames[0],radius,offset,blur)
                    tests.append(dict(radius=radius,offset=offset,blur=blur,short=x,long=y,
                                      B_minus_C_mag=2.5*np.log10(x/y)))
        out.append(dict(date=a["start"][:10],annulus=shifted,flanks=tests))
    return rounded(out)


def check_time():
    frames = [prepare(*load(m)) for group in ("webb1","webb2")
              for m in json.loads((HERE/(group+".json")).read_text()) if m["band"]=="F115W"]
    rows = []
    for radius in (.07,.09,.11):
        for offset in (.20,.24,.28):
            if offset<2*radius:
                continue
            for blur in (0.,.02,.03):
                ratios = [flanks(f,radius,offset,blur) for f in frames]
                rows.append(dict(radius=radius,offset=offset,blur=blur,ratios=ratios,
                                 spread=max(ratios)/min(ratios)))
    return rounded(rows)


if __name__=="__main__":
    out = check()
    for row in out:
        for key in ["annulus","flanks"]:
            v = [q["B_minus_C_mag"] for q in row[key]]
            print(row["date"],key,len(v),np.round(np.percentile(v,[0,50,100]),3))
    time = check_time()
    print("Widest F115W spread",max(time,key=lambda r:r["spread"]))
    save(HERE/"colour.json",dict(colour=out,time=time))
