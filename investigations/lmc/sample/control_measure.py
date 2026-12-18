"""Run the control protocol. Only the field list and off-target cutouts are accepted."""
import argparse
import csv
from itertools import product
import json

import numpy as np
from places import HERE, CACHE, EPOCHS
from control_io import cached, PLAN
from subtraction import align, difference, measure, sources, norm, BLUR

GAIA={f["field"]:f["stars"] for f in json.loads((HERE/"control_gaia.json").read_text())["fields"]}
OUT=CACHE/"control_results"


def centres(stars):
    # Same catalogue and background apertures at both dates. No light-curve selection.
    gaia=[(s[0],s[1:3],s[3]) for s in stars if max(abs(s[1]),abs(s[2]))<=5.25]
    for row in gaia:
        yield row
    for i,pt in enumerate(product([-4.05,-1.35,1.35,4.05],repeat=2)):
        if all(norm(np.subtract(pt,xy))>.30 for _,xy,_ in gaia):
            yield f"grid{i:02d}",list(pt),None


def jobs(field,epoch):
    cuts=PLAN["windows"][epoch]
    detector=field.split("-")[EPOCHS.index(epoch)]
    visits=list(csv.DictReader((CACHE/"visits_M.csv").read_text().splitlines()))
    return [dict(field=field,epoch=epoch,role=role,index=j,
                 dataset=f'r{visits[j]["visit_id"]}_0001_wfi{detector}_f146')
            for role,indices in cuts.items() for j in indices]


def one(field,epoch,blur=BLUR):
    stars=GAIA[field]
    entries=jobs(field,epoch)
    masks=[]
    overlays=[]
    for job in entries:
        record,planes=cached(job)
        arr,tie=align(record,planes,stars,blur)
        masks.append(dict(index=job["index"],role=job["role"],tie=tie))
        overlays.append(arr)
    present=[a for a in overlays if a is not None]
    rows=list(centres(stars))
    out=dict(field=field,epoch=epoch,frames=masks,entries=[],normalization={})
    if not present:
        out["entries"]=[dict(id=k,xy=xy,G=g,status="registration") for k,xy,g in rows]
        return out
    stack=np.stack([a if a is not None else np.full_like(present[0],np.nan) for a in overlays])
    on=np.array([j["role"]=="test" for j in entries])
    ref=~on
    for quadrant in product([-1,1],repeat=2):
        subset=[r for r in rows if tuple(np.where(np.array(r[1])>=0,1,-1))==quadrant]
        if not subset:
            continue
        scene=difference(stack,on,ref,quadrant)
        key=",".join(map(str,quadrant))
        if scene is None:
            out["normalization"][key]=None
        else:
            out["normalization"][key]=dict(kept=scene["keep"].tolist(),refs=scene["nrefs"].tolist(),
                gain=[float(x) if np.isfinite(x) else None for x in scene["gains"]])
            peaks=sources(scene["high"])
        for ident,xy,g in subset:
            outcome=measure(scene,peaks,np.array(xy)) if scene is not None else dict(status="normalization")
            out["entries"].append(dict(id=ident,xy=xy,G=g,**outcome))
    assert len(out["entries"])==len(rows)
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--field",choices=GAIA)
    p.add_argument("--epoch",choices=EPOCHS)
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    for f in [args.field] if args.field else list(GAIA):
        for ep in [args.epoch] if args.epoch else EPOCHS:
            row=one(f,ep)
            path=OUT/(f+"_"+ep+".json")
            if args.check:
                assert json.loads(path.read_text())==row
            else:
                path.write_text(json.dumps(row,allow_nan=False)+"\n",encoding="utf-8",newline="\n")
            print(f,ep,len(row["entries"]),sum(x["status"]=="ok" for x in row["entries"]),flush=True)
