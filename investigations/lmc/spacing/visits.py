"""Select new Roman exposures from footprints without looking at their pixels."""
import csv
import json
import numpy as np
from profiles import HERE, save, wrap, E, P
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from coverage import CACHE, read, unit
from frames import TARGET
from reserve import BAD
from validation import reference


def candidates():
    old = json.loads((HERE.parent/"frames_late.json").read_text())
    other = json.loads((HERE.parent/"frames_extra.json").read_text())
    seen = {r["index"] for r in old+other}
    assert len(seen)==123
    visits = list(csv.DictReader(read("visits_M.csv")))
    geometry = {r["fileSetName"]:r for r in json.loads((CACHE/"geometry.json").read_text())}
    rows = [geometry["r"+r["visit_id"]+"_0001_wfi14_f146"] for r in visits]
    corners = np.array([np.fromstring(r["s_region"][12:],sep=" ") for r in rows])
    t = Time([r["exposure_start_time"] for r in rows],format="isot",scale="utc")
    delay = (get_body_barycentric("earth",t)-get_body_barycentric("sun",t)).xyz.to_value("au").T@unit(TARGET[0])/173.1446327
    p = wrap((t.jd+33/86400+delay-E)/P)
    coords = (corners-corners[216]).reshape(len(rows),-1,2).mean(1)*3600
    features = np.column_stack([coords,np.ones(len(rows))])
    a = reference()[0]
    def native(r):
        return np.add(r["origin"],r["xy"][0])+np.linalg.solve(r["jac"],a)
    coef = np.linalg.lstsq(features[[r["index"] for r in old]],[native(r) for r in old],rcond=None)[0]
    pred = features@coef
    assert max(np.linalg.norm(pred[r["index"]]-native(r)) for r in old+other)<.10
    sep = np.linalg.norm(pred-BAD,axis=1)
    return [dict(index=i,dataset=rows[i]["fileSetName"],phase=p[i],clearance=sep[i])
            for i in range(216,len(rows)) if i not in seen]


def select():
    out = []
    for row in candidates():
        x = wrap(row["phase"]-.5*(abs(row["phase"])>.25))
        if row["clearance"]>=2.1 and abs(x)<.132:
            out.append(row)
    return out


if __name__=="__main__":
    jobs = select()
    print("Unopened visits",len(jobs))
    for s in (2.1,2.65):
        p = np.array([r["phase"] for r in jobs if r["clearance"]>=s])
        for c in (0,.5):
            x = wrap(p-c)
            print(s,c,np.histogram(x,np.arange(-.14,.141,.02))[0])
    save("visits.json",jobs)
