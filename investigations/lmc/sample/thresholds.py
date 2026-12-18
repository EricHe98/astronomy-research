"""Offline stress test using the original outcomes. The five-scale screen remains primary."""
import argparse
import csv
from collections import Counter
from itertools import combinations, product
import json
from math import dist, sqrt
from audit import HERE,read,rows,close,DATES

DEPTHS=(0.,.15,.28,.40,.56)
ROLES=("bright","alternative")
SETTINGS=[d+"_"+m for d,m in product(DATES,("raw","plane"))]


def outcome(r,limits,factor):
    if r["eligibility"]!="eligible":
        return "unavailable"
    coordinates=[[float(r[t+"_"+z]) for z in ("east","north")] for t in SETTINGS]
    delta=max(dist(a,b) for a,b in combinations(coordinates,2))
    close(delta,r["max_shift"])
    if min(float(r[t+"_fraction"])/limits[t.split("_")[0]] for t in SETTINGS)<=factor:
        return "weak"
    if delta>.1:
        return "inconsistent"
    offsets=[float(r[t+"_from_bright"]) for t in SETTINGS]
    if max(offsets)<=.10:
        return "bright"
    if min(offsets)>=.35 and max(float(r[t+"_from_alternative"]) for t in SETTINGS)<=.10:
        return "alternative"
    return "other_position"


def unique(data,role,depth):
    group=[r for r in data if r["eligibility"]=="eligible" and r["component"]==role and float(r["depth"])==depth]
    result=[]
    def position(r):
        return [float(r["primary_"+s]) for s in "en"]
    for r in sorted(group,key=lambda v:(v["field"],v["centre"])):
        if all(g["field"]!=r["field"] or dist(position(g),position(r))>.10 for g in result):
            result.append(r)
    return result


def limits(control):
    out={}
    for d in DATES:
        v=[r for r in control if r["date"]==d and r["band"]=="middle" and r["crowded"]=="1" and r["status"]=="ok"]
        scales=[]
        for omit in {r["detector"] for r in v}|{None}:
            x=[float(r["absolute"])**2 for r in v if r["detector"]!=omit]
            scales.append(sqrt(sum(x)/len(x)))
        out[d]=max(scales)
    return out


def verify():
    data=rows("recovery")
    control=rows("control_windows")
    noise=limits(control)
    info=read("recovery")
    for d in DATES:
        close(5*noise[d],info["cutoffs"][d])
    early={(r["field"],r["centre"]) for r in control if r["date"]=="early" and
           r["status"]=="ok" and r["band"]=="middle" and r["crowded"]=="1"}
    assert len(data)==len(early)*10==320
    assert {(r["field"],r["centre"],r["component"],float(r["depth"])) for r in data}=={
            (f,c,m,x) for (f,c),m,x in product(early,ROLES,DEPTHS)}
    for r in data:
        assert outcome(r,noise,5)==r["outcome"]
        if r["eligibility"]=="eligible":
            for i,d in enumerate(DATES):
                assert r[d+"_donor"].split("/")[0].split("-")[i]!=r["field"].split("-")[i]
    for name,depth in product(ROLES,DEPTHS):
        key=f"{name}_{depth:.2f}"
        found=unique(data,name,depth)
        t=info["trials"][key]["distinct"]
        assert len(found)==t["n"] and Counter(r["outcome"] for r in found)==t["by_outcome"]
        assert sum(depth>0 and r["outcome"]==name for r in found)==t["correct"]
    # Use one zero injection per scene. The other nominal component gives identical data.
    out=[]
    for factor in [0,3,4,5]:
        group={}
        for name,depth in [("bright",0),("bright",.28),("alternative",.28)]:
            x=unique(data,name,depth)
            group["zero" if not depth else name]=dict(Counter(outcome(r,noise,factor) for r in x))
        group["wrong_bright_any_nonzero_depth"]=sum(outcome(r,noise,factor)=="alternative"
            for depth in DEPTHS[1:] for r in unique(data,"bright",depth))
        out.append(dict(factor=factor,**group))
    wrong=any(r["outcome"] in ROLES and (float(r["depth"])==0 or
              (r["component"]=="bright" and r["outcome"]=="alternative")) for r in data)
    passed=not wrong
    for name in ROLES:
        x=unique(data,name,.28)
        good=[r for r in x if r["outcome"]==name]
        passed &= len(good)*2>=len(x) and len({r["field"] for r in good})>=3
    assert passed==info["passes"]
    dispositions=rows("dispositions")
    assert {r["ogle"] for r in dispositions}=={r["ogle"] for r in rows("sample") if r["role"]=="prospective"}
    assert all(int(r["new_target_images_examined"])==0 for r in dispositions)
    assert all(("recovery" in r["reasons"])!=passed for r in dispositions)
    print(f"{len(data)} grid entries verified. Primary decision = {passed}")
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    result=verify()
    if args.check:
        assert result==read("thresholds")
    else:
        (HERE/"thresholds.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
    for item in result:
        print(item)
