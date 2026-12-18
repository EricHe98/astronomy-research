"""Exploratory recalibration using the geometry of saturated stars away from the target."""
import json

import numpy as np
from scipy.ndimage import center_of_mass, label
from scipy.spatial import cKDTree

from discovery_frames import BASE, HALF, LEDGER, OUT, write
from guided_test import GUIDED, summarize
from registration import catalog, image, peaks, transform


def centers(f, base):
    with np.load(base/(f["dataset"]+".npz"),allow_pickle=False) as archive:
        sat = (archive["dq"] & 2)!=0
    lab,n = label(sat)
    sizes = np.bincount(lab.ravel())
    ids = np.flatnonzero((sizes>=5)&(sizes<90))
    xy = np.array(center_of_mass(sat,lab,ids))[:,::-1]
    ok = ((xy.min(axis=1)>6)&(xy.max(axis=1)<len(sat)-7)&
          (np.linalg.norm(xy-HALF,axis=1)>16))
    return xy[ok],sizes[ids[ok]]


def measure(f,base,stars,en,ref):
    d = image(f,base)
    xy,sizes = centers(f,base)
    sky = transform(f,xy)
    dist,idx = cKDTree(sky).query(en)
    mutual = cKDTree(en).query(sky)[1][idx]==np.arange(len(stars))
    ii = np.flatnonzero((dist<.20)&mutual)
    if len(ii)<10:
        raise ValueError("Too few independent clipped cores")
    shifts = sky[idx[ii]]-en[ii]
    offset = np.median(shifts,axis=0)
    loo = np.array([s-np.median(np.delete(shifts,j,axis=0),axis=0) for j,s in enumerate(shifts)])
    err = np.linalg.norm(loo,axis=1)
    near = np.argsort(np.linalg.norm(en[ii],axis=1))[:len(ii)//2]
    large = np.argsort(-sizes[idx[ii]])[:len(ii)//2]
    fits = peaks(d,inner=True)
    loc = transform(f,fits[:,:2])-offset
    row = dict(index=ref["index"],dataset=f["dataset"],n=len(ii),offset=offset.tolist(),
               near=np.median(shifts[near],axis=0).tolist(),large=np.median(shifts[large],axis=0).tolist(),
               median_loo_arcsec=float(np.median(err)),p90_loo_arcsec=float(np.percentile(err,90)),
               ties=[dict(id=stars[i]["source_id"],core_size=int(sizes[idx[i]]),xy=xy[idx[i]].tolist(),
                          en_delta=delta.tolist()) for i,delta in zip(ii,shifts)],
               exclusions=[],peaks=[dict(en_arcsec=p.tolist(),xy=v[:2].tolist(),width_pix=float(v[2]),
                                          peak_uJy_pixel=float(v[3]),scatter=float(v[4]))
                                    for p,v in zip(loc,fits) if np.linalg.norm(p)<=1.])
    if not f["used"]:
        row["exclusions"].append("central mask")
    if ref["peak"]<=.75:
        row["exclusions"].append("correlation")
    if row["median_loo_arcsec"]>.06:
        row["exclusions"].append("registration")
    return row


def main():
    primary = json.loads((OUT/"guided_result.json").read_text())
    guided = json.loads((OUT/"guided_frames.json").read_text())
    initial = json.loads(LEDGER.read_text())
    previous = json.loads((OUT/"discovery_registration.json").read_text())
    stars,en = catalog(guided["icrs_deg"])
    rows = []
    for f,r in zip(guided["frames"],primary["frames"],strict=True):
        if f["dataset"]!=r["dataset"]:
            raise ValueError("Frame mismatch")
        rows.append(measure(f,GUIDED,stars,en,r))
    first = []
    for i,(f,r) in enumerate(zip(initial["frames"],previous["frames"],strict=True)):
        if "gaia_tie" in r:
            x = measure(f,BASE,stars,en,dict(index=i+1,peak=r["peak"]))
            x["difference_from_unclipped_solution"] = (
                np.array(x["offset"])-r["gaia_tie"]["offset"]).tolist()
            first.append(x)
    summary = summarize(rows)
    result = dict(method="Post hoc DQ saturation cores, no flux taken from clipped stars",
                  guided_summary=summary,guided=rows,initial=first)
    write(OUT/"mask_registration.json",result)
    print("references",min(r["n"] for r in rows),max(r["n"] for r in rows))
    print("LOO residuals",np.percentile([r["median_loo_arcsec"] for r in rows],[0,50,100]))
    print("initial changes",np.round([x["difference_from_unclipped_solution"] for x in first],4))
    print("sample",summary["usable"])
    for key,v in summary["tests"].items():
        print(key,v)


if __name__=="__main__":
    main()
