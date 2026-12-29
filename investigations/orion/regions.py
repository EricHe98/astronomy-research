"""A fixed test across the 17 published iron-feature neighborhoods."""
import json
import sys
from scipy.ndimage import gaussian_filter,maximum_filter
from motion import field_state,stamp,projector,search
from registration import east_north
from inventory import HERE,save
import numpy as np
from inventory import DEC
from prior import SPAN,DEG
# Source coordinates and angular motions from Bally et al. (2015), Table 2.
FE = [
 (12.521,50.12,.68,345),(12.165,39.09,.81,345),(12.274,37.96,.79,354),
 (12.353,38.94,.55,349),(12.898,34.12,.59,1),(12.932,34.87,.61,3),
 (13.066,35.39,.61,355),(13.052,39.01,.61,354),(13.010,40.81,.56,350),
 (13.308,54.78,.41,354),(13.386,56.16,.53,353),(13.354,53.14,.33,357),
 (12.592,56.23,.27,354),(12.795,65.50,.49,354),(11.502,67.20,.92,338),
 (11.680,70.86,.71,326),(11.792,72.81,.41,329)]

def predicted(row):
    ra,dec,dx,pa = row
    point = np.array([(ra-12.58)*15*np.cos(DEC*DEG),52.6-dec])
    v = dx/SPAN*np.array([np.sin(pa*DEG),np.cos(pa*DEG)])
    return point+9.76*v,v*4.02


def centers():
    # Use the earlier image only. Select a bright compact peak near
    # each broad prediction. Associations are regions, not unique parcels.
    r,w = stamp("F162M","NIRCAM")
    a = np.where(np.isfinite(w["data"]),w["data"],20.)
    smooth = gaussian_filter(a,2.25)
    h = smooth-gaussian_filter(smooth,12)
    y,x = np.where((h==maximum_filter(h,12))&(h>3.5))
    en = east_north(r,np.column_stack([x,y]))
    out = []
    for i,row in enumerate(FE):
        pos,expect = predicted(row)
        delta = np.linalg.norm(en-pos,axis=1)
        nearby = np.where(delta<1.32)[0]
        j = nearby[np.argmax(h[y[nearby],x[nearby]])]
        point = en[j]
        # A very bright stellar peak, multiple possible template matches
        # or an affected Webb core is a recorded exclusion.
        flags = []
        if h[y[j],x[j]]>100:
            flags.append("bright")
        if min([np.linalg.norm(point-p["center"]) for p in out]+[10.])<.45:
            flags.append("duplicate")
        if i==0:
            flags.append("primary_pair")
        out.append(dict(number=i+1,catalog=list(row),prediction=pos.tolist(),center=point.tolist(),
                        height=float(h[y[j],x[j]]),expect=expect.tolist(),flags=flags))
    return out


def one(row,det):
    if row["flags"]:
        return dict(skip=row["flags"])
    try:
        st = field_state("F158",det,np.array(row["center"]),np.array(row["expect"]))
    except ValueError as ex:
        return dict(skip=[str(ex)])
    results = []
    for radius,blur,degree in ((.60,.087,1),(.46,.087,1),(.76,.087,2),(.60,.067,2),(.60,.107,1)):
        p = projector(st,radius,blur,degree)
        if p["mask"].sum()<30:
            return dict(skip=["mask"])
        test = search(p,st["pred"])
        results.append(test)
    offsets = np.asarray([z["peaks"][0]["offset"] for z in results])
    corr = np.asarray([z["peaks"][0]["correlation"] for z in results])
    secondary = [max([q["correlation"] for q in z["peaks"][1:]
                      if np.linalg.norm(np.subtract(q["offset"],v))>.15]+[-1]) for v,z in zip(offsets,results)]
    nominal = offsets[0]
    scatter = float(np.max(np.linalg.norm(offsets-nominal,axis=1)))
    margins = corr-secondary
    local = dict(correlation=bool(corr.min()>.70),spread=bool(scatter<.085),
                 unique=bool(margins[0]>.12),bounds=bool(np.max(abs(nominal))<.80))
    return dict(tests=results,offset=nominal.tolist(),scatter=scatter,margin=margins[0],
                gates=local,consistent=all(local.values()))


def main(det):
    fields = centers()
    rows = []
    for r in fields:
        z = one(r,det)
        rows.append(dict(**r,**z))
        if "skip" in z:
            print(r["number"],z["skip"])
        else:
            print(r["number"],np.round(z["offset"],3),np.round(r["expect"],3),
                  np.round([z["tests"][0]["peaks"][0]["correlation"],z["scatter"],z["margin"]],3),
                  z["consistent"],flush=True)
    save(HERE/("regions_"+det+".json"),rows)


if __name__=="__main__":
    main(sys.argv[1])
