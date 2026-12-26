"""Use sky footprints to preselect previously unopened visits far from a fixed bad pixel."""
import argparse
import csv
import json
import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

from coverage import CACHE,read,unit
from frames import TARGET,FIELD,HERE,load,download
from validation import LATE,reference
from field import phases,measure
from optical import save

BAD = np.array([1985,462])


def choose():
    visits = list(csv.DictReader(read("visits_M.csv")))
    g = {r["fileSetName"]:r for r in json.loads((CACHE/"geometry.json").read_text())}
    selected = [g["r"+v["visit_id"]+"_0001_wfi14_f146"] for v in visits]
    poly = np.array([np.fromstring(r["s_region"][12:],sep=" ") for r in selected])
    t = Time([r["exposure_start_time"] for r in selected],scale="utc",format="isot")
    hjd = t.jd+33/86400+(get_body_barycentric("earth",t)-get_body_barycentric("sun",t)).xyz.to_value("au").T@unit(TARGET[0])/173.1446327
    cat = json.loads((HERE/"catalog.json").read_text())["entries"][FIELD[0]]["current"]
    phase = ((hjd-cat["hjd"])/cat["period"]+.5)%1-.5
    first = json.loads((HERE/"frames_late.json").read_text())
    assert [r["index"] for r in first]==LATE
    features = (poly-poly[LATE[0]]).reshape(len(poly),-1,2).mean(1)*3600
    mat = np.column_stack([features,np.ones(len(features))])
    pred = []
    for pos in reference()[:2]:
        native = np.array([np.add(r["origin"],r["xy"][0])+np.linalg.solve(r["jac"],pos) for r in first])
        coef = np.linalg.lstsq(mat[LATE],native,rcond=None)[0]
        predict = mat@coef
        err = np.linalg.norm(predict[LATE]-native,axis=1).max()
        if err>.10:
            raise ValueError("Unreliable pixel prediction")
        pred.append(np.linalg.norm(predict-BAD,axis=1))
    sep = np.min(pred,axis=0)
    allowed = (np.arange(len(visits))>=216)&~np.isin(np.arange(len(visits)),LATE)&(sep>=2.65)
    labels = dict(primary=abs(phase)<.035,secondary=abs(phase)>.465,
                  baseline=(abs(phase)>.17)&(abs(phase)<.33))
    jobs = []
    for key,mask in labels.items():
        indexes = np.where(mask&allowed)[0]
        if key=="baseline":
            indexes = indexes[::2]
        print(key,len(indexes),np.round(phase[indexes],3),np.round(sep[indexes],2))
        for i in indexes:
            jobs.append(dict(index=int(i),role=key,phase=phase[i],clearance=sep[i]))
    return dict(bad=BAD.tolist(),jobs=sorted(jobs,key=lambda z:z["index"]))


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--fetch",action="store_true")
    opt = cli.parse_args()
    selection = choose()
    if not opt.fetch:
        save("selection.json",selection)
    else:
        expected = json.loads((HERE/"selection.json").read_text())
        assert [(z["index"],z["role"]) for z in selection["jobs"]]==[(z["index"],z["role"]) for z in expected["jobs"]]
        download("extra",[z["index"] for z in expected["jobs"]],14)
