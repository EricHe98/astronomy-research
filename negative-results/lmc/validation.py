"""Frozen positions, windows and thresholds for the second Roman epoch."""
import argparse
import json
import numpy as np
from frames import download,FIELD,load,HERE
from field import phases,measure
from optical import save

LATE = sorted(set([222,231,243,260,277,288,300,309,349,359,372,388,409,430,446,454,462,470,
                   478,486,494,502,510,519,525,531,536,541,547,558,572,586,599,610,620,627,
                   664,672,682,694,711,727,742,754,763,770,777,784,790,794]
                  +list(range(316,341,2))+list(range(634,657,2))))


def reference():
    sky = np.array(json.loads((HERE/"field_early.json").read_text())["positions"])
    keep = np.linalg.norm(sky-(sky[0]+sky[2])/2,axis=1)<8.5
    assert all(keep[:3])
    return sky[keep]


def windows(ph):
    return dict(primary=np.abs(ph[:,0])<.022,secondary=np.abs(ph[:,0])>.478,
                baseline=(np.abs(ph[:,0])>.17)&(np.abs(ph[:,0])<.33))


def run(stage="late"):
    batch = list(load(stage))
    sky = reference()
    catalog = json.loads((HERE/"catalog.json").read_text())["entries"]
    ph = phases(batch,catalog)
    win = windows(ph)
    if stage=="extra":
        jobs = json.loads((HERE/"selection.json").read_text())["jobs"]
        assert [z["index"] for z in jobs]==[row[0]["index"] for row in batch]
        win = {name:np.array([z["role"]==name for z in jobs]) for name in win}
    output = {}
    for name in ("primary","secondary"):
        test = measure(batch,sky,ph,win[name],win["baseline"])
        dist = np.linalg.norm(np.array(test["image"]["position"])-sky[:2],axis=1)
        r = test["radii"]["2.1"]
        good = np.isfinite(np.asarray(r["light"],float)[:,:2]).all(axis=1)
        n,base = int(good[win[name]].sum()),int(good[win["baseline"]].sum())
        flags = dict(events=n>=8 and base>=12,comparison=r["controls"]>=15,
                     position=bool(dist[0]<.12 and dist[1]>.35),
                     depth=bool(r["depth"][0]>max(.15,5*r["controls_mad"],r["max_abs"])),
                     other=bool(abs(r["depth"][1])<.06),
                     apertures=all(v["depth"][0]>v["depth"][1] for v in test["radii"].values()))
        test.update(distances=dist.tolist(),valid_eclipse=n,valid_baseline=base,checks=flags)
        output[name] = test
        print(name,n,base,np.round(dist,3),flags)
        for k,v in test["radii"].items():
            print(k,np.round(v["depth"],4),v["controls"],round(v["controls_mad"],4),round(v["max_abs"],4))
    output["primary_deeper"] = bool(output["primary"]["radii"]["2.1"]["depth"][0]>
                                    output["secondary"]["radii"]["2.1"]["depth"][0])
    f = np.array(output["primary"]["radii"]["2.1"]["light"],float)
    if stage=="late":
        on = abs(ph[:,1])<.025
        off = (abs(ph[:,1])>.16)&(abs(ph[:,1])<.34)&win["baseline"]
        output["other_binary"] = dict(on=int(on.sum()),off=int(off.sum()),
            depths=(1-np.nanmedian(f[on],axis=0)/np.nanmedian(f[off],axis=0)).tolist())
        print(output["other_binary"])
    save("validation.json" if stage=="late" else "extra.json",output)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--extra",action="store_true")
    args = p.parse_args()
    if args.fetch:
        assert min(LATE)>=216 and max(LATE)<795
        download("late",LATE,14)
    run("extra" if args.extra else "late")
