"""Exercise the frozen estimator on the two previously examined binaries only."""
import argparse
import csv
import hashlib
import json

import numpy as np
from places import CACHE,HERE,cohort,dump
from optical import coord,fetch,VIZIER,GAIA
from frames import load,FIELD
from subtraction import align,difference,measure,sources,norm,BLUR,STEP,HALF,RADIUS

OLD=HERE.parent
CENTRES=np.array([coord(r) for r in json.loads((OLD/"coverage.json").read_text())["individuals"]
                  if r["id"] in FIELD])
PIVOT=CENTRES.mean(axis=0)
FACTOR=3600*np.array([np.cos(np.deg2rad(PIVOT[1])),1.])
POSITIONS=np.array([(np.asarray(json.loads((OLD/"catalog.json").read_text())
                      ["entries"][name]["current"]["coord"])-PIVOT)*FACTOR for name in FIELD])


def references():
    stars={}
    for r in json.loads((OLD/"optical.json").read_text())["targets"]:
        if r["id"] not in FIELD:
            continue
        path=CACHE/"gaia"/(r["id"]+".tsv")
        raw=fetch(path,VIZIER,GAIA|{"-c":r["center"]})
        lines=[s for s in raw.decode(errors="replace").splitlines() if s.strip() and not s.startswith("#")]
        assert hashlib.sha256("\n".join(lines).encode()).hexdigest()==r["gaia_table_hash"]
        for entry in list(csv.DictReader(lines,delimiter="\t"))[2:]:
            z={k:v.strip() for k,v in entry.items()}
            if not all(z[k] for k in ["pmRA","pmDE","Gmag","RUWE"]) or float(z["RUWE"])>=1.4:
                continue
            xy=(np.array([float(z["RA_ICRS"]),float(z["DE_ICRS"])])-PIVOT)*FACTOR
            xy+=.0109*np.array([float(z["pmRA"]),float(z["pmDE"])])
            if norm(POSITIONS-xy).min()>1.35:
                stars[z["Source"]]=[z["Source"],*xy,float(z["Gmag"]),True]
    return list(stars.values())


def run(names,stars,blur=BLUR):
    frames=[f for name in names for f in load(name)]
    assert len({r["dataset"] for r,*_ in frames})==len(frames)
    stack=[]
    for record,*planes in frames:
        record=dict(record,xy=np.mean(record["xy"],axis=0))
        image,tie=align(record,planes,stars,blur)
        stack.append(image)
    shape=next(s.shape for s in stack if s is not None)
    cube=np.stack([s if s is not None else np.full(shape,np.nan) for s in stack])
    results=[]
    for j,ident in enumerate(FIELD):
        c=next(r for r in cohort() if r["ogle"]==ident)
        ph=np.abs(((np.array([r["hjd"][j] for r,*_ in frames])-float(c["epoch_hjd"]))
                   /float(c["period_days"])+.5)%1-.5)
        on,ref=ph<.04,(ph>.15)&(ph<.35)
        scene=difference(cube,on,ref,np.where(POSITIONS[j]>=0,1,-1))
        row=dict(id=ident,stages=names,n=len(frames),n_on=int(on.sum()),n_ref=int(ref.sum()),
                 registration_failed=sum(s is None for s in stack))
        if scene is None:
            row["status"]="normalization"
        else:
            peaks=sources(scene["high"])
            result=measure(scene,peaks,POSITIONS[j])
            # Diagnose the frozen mask at every peak that can veto the window.
            # Counts are after registration and the same normalization cuts.
            row["required_on_ref"]=[max(4,int(np.ceil(.7*k.sum()))) for k in [on,ref]]
            row["checks"]=[]
            for pos,value in peaks:
                if norm(pos-POSITIONS[j])>RADIUS or value<=.2*result.get("peak",np.inf):
                    continue
                iy,ix=np.rint(pos[::-1]/STEP).astype(int)+HALF
                valid=np.isfinite(cube[:,iy,ix]) & scene["keep"]
                row["checks"].append(dict(offset=(pos-POSITIONS[j]).tolist(),
                    available_on_ref=[int((valid&k).sum()) for k in [on,ref]],
                    peak_ratio=value/result["peak"],passes=bool(scene["valid"][iy,ix])))
            row.update(result)
            for label in ["bright","loss","gain"]:
                if label in row:
                    xy=row["bright"] if label=="bright" else row[label]["position"]
                    row[label+"_relative_to_catalog"]=(xy-POSITIONS[j]).tolist()
        results.append(row)
    return results


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    p.add_argument("--fetch",action="store_true",help="Restore only the 149 previously measured pilot stamps")
    args=p.parse_args()
    if args.fetch:
        from concurrent.futures import ThreadPoolExecutor
        from frames import STORE,frame
        STORE.mkdir(exist_ok=True,parents=True)
        manifest=[r for k in ["early","late","extra"]
                  for r in json.loads((OLD/("frames_"+k+".json")).read_text())]
        assert len({r["dataset"] for r in manifest})==len(manifest)==149
        with ThreadPoolExecutor(4) as pool:
            tasks=[(r["index"],r["dataset"]) for r in manifest]
            for expect,actual in zip(manifest,pool.map(frame,tasks),strict=True):
                for key in ["index","dataset","version","header_sha256","sha256"]:
                    assert expect[key]==actual[key],(key,expect["dataset"])
    stars=references()
    result=[r for names in [["early"],["late","extra"]] for r in run(names,stars)]
    if args.check:
        assert result==json.loads((HERE/"pilot_replay.json").read_text())
    else:
        dump("pilot_replay.json",result)
    for row in result:
        print(row["id"],row["stages"],row["n_on"],row["n_ref"],row["status"],row.get("band"),
              row.get("coverage"),row.get("loss"))
