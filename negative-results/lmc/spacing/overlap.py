"""Check time overlap and masking of the other known eclipsing binary."""
import json
from profiles import HERE,CUTS,wrap,optical,pair,save
import numpy as np


def match(data,days):
    # Within each eclipse window, retain nights with at least one observation
    # near the other minimum within the stated time in either direction.
    x = data[:,1]
    t = data[:,0]
    primary = abs(x)<.13
    secondary = abs(x)>.37
    use = np.zeros(len(t),bool)
    for event,other in ((primary,secondary),(secondary,primary)):
        use[event] = np.min(abs(t[event,None]-t[other][None,:]),axis=1)<=days
    return data[use]


def measure(data):
    z = pair(data)
    return dict(n=len(data),D=z["D"] if z else None)


def main():
    ref = json.loads((HERE.parent/"catalog.json").read_text())["entries"]["OGLE-LMC-ECL-12694"]["current"]
    a = optical("I")
    out = []
    for i in range(4):
        data = a[np.searchsorted(CUTS,a[:,0])==i]
        phase = wrap((data[:,0]-ref["hjd"])/ref["period"])
        safe = (abs(phase)>.085)&(abs(phase)<.415)
        results = {"neighbor_mask":measure(data[safe])}
        for days in (15,45,90):
            results[str(days)] = measure(match(data,days))
        print(i,results)
        out.append(results)
    save("overlap.json",out)


if __name__=="__main__":
    main()
