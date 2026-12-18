"""Is the change in the faint control C unusual at this brightness and background?"""
import json

import numpy as np
from scipy.spatial import cKDTree

from acs_photometry import ACS, OUT, fields, write


def main():
    with np.load(ACS/"apr_sources.npz",allow_pickle=False) as saved:
        a = {k:saved[k] for k in saved.files}
    may = fields(json.loads((OUT/"acs_may.json").read_text())[0])
    control = json.loads((OUT/"optical_checks.json").read_text())["may"]["tests"]["C"]
    index = np.argmin(np.linalg.norm(a["en"]-control["april_position"],axis=1))
    dist,j = cKDTree(may["en"]).query(a["en"])
    reciprocal = cKDTree(a["en"]).query(may["en"])[1][j]==np.arange(len(j))
    eligible = (a["match"] & (dist<.10)&reciprocal&(a["v_near"]>3)&(a["i_near"]>3)
                &(may["distance"][j]>3)&(a["v_phot"][:,2]>0)&(a["i_phot"][:,2]>0)
                &(may["phot"][j,2]>0))
    if not eligible[index]:
        raise ValueError("Control C is not eligible")
    sky = a["v_phot"][:,0]
    result = {}
    for k in (3,4):
        first,second = a["v_phot"][:,k],may["phot"][j,k]
        dm = second-first
        mean = (first+second)/2
        near = eligible & (a["radius"]>2)&(abs(mean-mean[index])<=.5)
        for label,use in [("brightness",near),("brightness_sky",near&(sky>sky[index]/3)&(sky<sky[index]*3))]:
            name = f"{k-1}px_{label}"
            if not use.sum():
                result[name] = dict(n=0)
                continue
            median = np.median(dm[use])
            departures = abs(dm[use]-median)
            target = abs(dm[index]-median)
            result[name] = dict(n=int(use.sum()),at_least_as_large=int((departures>=target).sum()),
                                target_change=float(dm[index]),median_change=float(median),
                                robust_scatter=float(1.4826*np.median(departures)))
            print(name,result[name])
    write(OUT/"control_scatter.json",result)


if __name__=="__main__":
    main()
