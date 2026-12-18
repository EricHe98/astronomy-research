"""Blind test of detector-mask transfer, followed by a separate F158 target step."""
import sys
import json
import numpy as np
import pandas as pd
from preflight import HERE,STAR,save
from roman_frames import DIR
from roman_calibrate import collect,calibrate,visits,slopes


def masks(band):
    t=pd.read_csv(HERE/"windows.csv").sort_values(["block","exposure_start_time","fileSetName"])
    frames=t[t.optical_element=="F158"]
    ref=t[t.optical_element==band]
    assert len(frames)==len(ref)==36 and np.array_equal(frames.block.values,ref.block.values)
    out={}
    for key,donor in zip(frames.fileSetName,ref.fileSetName):
        with np.load(DIR/(donor+"_target.npz")) as f:
            out[key]=np.isfinite(f["data"][0])&((f["dq"][0]&3)==0)
    return out


def summarize(s):
    b=s[(s.source!=STAR)&(s.ring==5)&(s.blocks>=7)]
    scatter=b.scatter.median()
    p90=b.amplitude.abs().quantile(.9)
    return dict(n=len(b),scatter=scatter,p90=p90,
                passed=bool(len(b)>=10 and scatter<.02 and p90<.04))


def run(target):
    if target and not json.loads((HERE/"mask_advance.json").read_text())["pass"]:
        raise ValueError("Stop at the control stage")
    data=collect("F158","controls",.8)
    results={}
    series=[]
    for label in ["ordinary","F184"]+(["F158","original90"] if target else []):
        if label=="ordinary":
            stars=data
            if target:
                stars=pd.concat([data,collect("F158","target",.8)])
            d=calibrate(stars)
        elif label=="original90":
            d=calibrate(pd.concat([collect("F158",tag) for tag in ("controls","target")]))
        else:
            copied=collect("F158","controls",.8,masks(label))
            d=calibrate(copied,ordinary=data)
        z=visits(d)
        s=slopes(z)
        results[label]=summarize(s)
        series.append([item.assign(test=label) for item in [d,z,s]])
    for name,parts in zip(["photometry","visits","slopes"],zip(*series)):
        save(pd.concat(parts,ignore_index=True),"F158_"+name)
    results["pass"]=all(v["passed"] for k,v in results.items() if k!="original90")
    output="mask_target" if target else "mask_advance"
    (HERE/(output+".json")).write_text(json.dumps(results,indent=2)+"\n")
    print(results)
    if target:
        out=pd.concat([row[2] for row in series])
        print(out[out.source==STAR].to_string(index=False))


if __name__=="__main__":
    run("--target" in sys.argv)
