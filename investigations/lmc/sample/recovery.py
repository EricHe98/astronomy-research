"""Conditional recovery on comparison fields only. See RECOVERY.md for the locked grid."""
import argparse
import csv
import io
import itertools
import json
from collections import Counter
from functools import lru_cache

import numpy as np
from scipy.ndimage import map_coordinates

from control_measure import GAIA, jobs, cached, OUT
from places import HERE, EPOCHS
from subtraction import align, difference, measure, sources, GRID, HALF, STEP, norm

DEPTHS = (0, .15, .28, .40, .56)
ROLES = ("alternative", "bright")
CONTROL = json.loads((HERE/"control_decision.json").read_text())
FIELDS = {v["field"] for v in CONTROL["astrometry"] if v["pass"]}


def comparison():
    rows = {}
    for f,d in itertools.product(sorted(GAIA), EPOCHS):
        doc = json.loads((OUT/f"{f}_{d}.json").read_text())
        rows.update({(f,v["id"],d):v for v in doc["entries"]})
    return rows


def paired(row):
    return row["status"]=="ok" and row["band"]=="middle" and bool(row["neighbors"])


def scales(rows):
    result = {}
    for i,d in enumerate(EPOCHS):
        values = [(k[0].split("-")[i], max(abs(v[t]["fraction"]) for t in ("loss","gain")))
                  for k,v in rows.items() if k[-1]==d and paired(v)]
        assert len(values)==CONTROL["bins"]["middle_pair"][d]["n"]
        result[d] = {omit:float(np.sqrt(np.mean([v*v for det,v in values if det!=omit])))
                     for omit in ["all"]+sorted({det for det,v in values})}
    return result


@lru_cache(maxsize=6)
def cube(f,d):
    batch = jobs(f,d)
    stack = [align(*cached(r),GAIA[f])[0] for r in batch]
    assert all(a is not None for a in stack)  # All 480 registered in the control audit.
    return np.stack(stack), np.array([r["role"]=="test" for r in batch])


@lru_cache(maxsize=24)
def scene(f,d,quadrant):
    stack,on = cube(f,d)
    out = difference(stack,on,~on,quadrant)
    return out,sources(out["high"])


def get(f,d,row):
    return scene(f,d,tuple(np.where(np.array(row["xy"])>=0,1,-1)))


def profile(rows,k):
    f,c,d = k
    r = rows[k]
    frame,_ = get(f,d,r)
    delta = GRID - np.asarray(r["bright"])
    radius = norm(delta)
    patch = frame["high"]
    if np.max(np.abs(r["bright"]))+.54>HALF*STEP or not frame["valid"][radius<=.54].all():
        return None
    sky = np.median(patch[(radius>=.45)&(radius<=.54)])
    # Taper in the measured donor grid. Exterior pixels cannot carry an adjacent star.
    data = np.where(radius<.54,(patch-sky)*np.clip((.54-radius)/.09,0,1),0.)
    return data,np.array(r["bright"])


def donors(rows):
    bank = {}
    for i,d in enumerate(EPOCHS):
        candidates = [k for k,v in rows.items() if k[-1]==d and v["status"]=="ok"
                      and v["band"]=="bright" and not v["neighbors"]]
        for k in sorted(candidates,key=lambda k:-rows[k]["peak"]):
            if any(a.split("-")[i]==k[0].split("-")[i] for a,c,s in bank if s==d):
                continue
            p = profile(rows,k)
            if p is not None:
                bank[k] = p
            if sum(key[-1]==d for key in bank)>=2:
                break
    return bank


def transplant(bank,f,d,at):
    i = EPOCHS.index(d)
    key = next(k for k in bank if k[-1]==d and k[0].split("-")[i]!=f.split("-")[i])
    data,origin = bank[key]
    coords = (GRID-at+origin)/STEP+HALF
    shifted = map_coordinates(data,np.moveaxis(coords[...,::-1],-1,0),order=1,cval=0.)
    central = map_coordinates(data,(origin[::-1,None]/STEP+HALF),order=1)[0]
    assert central>0
    return shifted/central, key[0]+"/"+key[1]


def adjusted(diff,xy):
    delta = GRID-xy
    r = norm(delta)
    ring = (r>=1.30)&(r<=1.85)
    use = ring&np.isfinite(diff)
    minimum = .60*ring.sum()
    if use.sum()<minimum:
        return None
    design = np.column_stack([np.ones(use.sum()),delta[use]])
    y = diff[use]
    keep = np.ones(len(y),bool)
    for step in range(4):
        if keep.sum()<minimum:
            return None
        beta = np.linalg.lstsq(design[keep],y[keep],rcond=None)[0]
        err = y-design@beta
        scale = 1.4826*np.median(np.abs(err[keep]-np.median(err[keep])))
        keep = np.abs(err)<=max(3.5*scale,1e-8)
    return diff-beta[0]-delta@beta[1:]


def interpret(v,early,sigma):
    if v["status"]!="ok":
        return v["status"]
    if v["band"]!="middle":
        return "different_band"
    if not v["neighbors"]:
        return "no_pair"
    if norm(np.subtract(v["bright"],early["bright"]))>.1:
        return "changed_bright"
    if not any(norm(np.subtract(n[1:],early["neighbors"][0][1:]))<=.10 for n in v["neighbors"]):
        return "missing_alternative"
    if 1-v["neighbors"][0][0]<=2*sigma:
        return "tie"
    return "eligible"


def prepare(rows,bank,f,c,sigma):
    early = rows[f,c,"early"]
    xy = np.array(early["xy"])
    base = np.array(early["bright"])
    ratio,*alt = early["neighbors"][0]
    meta = dict(field=f,centre=c,separation=float(norm(base-alt)),ratio=ratio,
                primary_e=base[0],primary_n=base[1],alternative_e=alt[0],alternative_n=alt[1])
    parts = {}
    for d in EPOCHS:
        v = rows[f,c,d]
        why = interpret(v,early,sigma[d])
        meta[d+"_status"] = why
        if why!="eligible":
            continue
        frame,peaks = get(f,d,v)
        plane = adjusted(frame["loss"],xy)
        if plane is None:
            meta[d+"_status"]="background"
            continue
        other = min(v["neighbors"],key=lambda n:norm(np.subtract(n[1:],alt)))
        parts[d] = {}
        for role,loc,contrast in [("alternative",alt,other[0]),("bright",base,1.)]:
            kernel,member = transplant(bank,f,d,loc)
            meta[d+"_donor"] = member
            parts[d][role] = (frame,peaks,kernel*v["peak"]*contrast,plane,np.asarray(other[1:]))
    meta["eligibility"] = ("field" if f not in FIELDS else
                        next((meta[d+"_status"] for d in EPOCHS if meta[d+"_status"]!="eligible"),"eligible"))
    return meta,parts,xy


def trial(meta,parts,xy,sigma,role,depth):
    row = dict(meta,component=role,depth=depth)
    if row["eligibility"]!="eligible":
        return dict(row,outcome="unavailable")
    pos = []
    signal,bright,alt = True,True,True
    for d in EPOCHS:
        frame,peaks,unit,plane,second = parts[d][role]
        for method,original in (("raw",frame["loss"]),("plane",plane)):
            synthetic = dict(frame,loss=original+unit*depth)
            result = measure(synthetic,peaks,xy)
            assert result["status"]=="ok"
            m = result["loss"]
            tag = d+"_"+method
            row[tag+"_fraction"] = m["fraction"]
            row[tag+"_east"],row[tag+"_north"] = m["position"]
            row[tag+"_from_bright"] = m["offset"]
            row[tag+"_from_alternative"] = float(norm(second-m["position"]))
            signal &= m["fraction"]>5*sigma[d]
            bright &= m["offset"]<=.10
            alt &= m["offset"]>=.35 and row[tag+"_from_alternative"]<=.10
            pos.append(m["position"])
    row["max_shift"] = max(float(norm(np.subtract(x,y))) for x,y in itertools.combinations(pos,2))
    row["outcome"] = ("weak" if not signal else "inconsistent" if row["max_shift"]>.10 else
                      "alternative" if alt else "bright" if bright else "other_position")
    return row


def stats(group):
    return dict(n=len(group), correct=sum(r["outcome"]==r["component"] and r["depth"]>0 for r in group),
                by_outcome=dict(Counter(r["outcome"] for r in group)),
                fields=len({r["field"] for r in group if r["outcome"]==r["component"] and r["depth"]>0}))


def equivalent(a,b):
    return a["field"]==b["field"] and np.hypot(a["primary_e"]-b["primary_e"],a["primary_n"]-b["primary_n"])<=.10


def distinct(group):
    # Resolve duplicate apertures by centre name, never by successful recovery.
    keep = []
    for r in sorted(group,key=lambda v:(v["field"],v["centre"])):
        if all(not equivalent(r,k) for k in keep):
            keep.append(r)
    return keep


def summarize(results):
    data = {}
    for role,depth in itertools.product(ROLES,DEPTHS):
        allrows = [r for r in results if r["component"]==role and r["depth"]==depth]
        eligible = [r for r in allrows if r["eligibility"]=="eligible"]
        independent = distinct(eligible)
        out = dict(all_early=stats(allrows),eligible=stats(eligible),distinct=stats(independent))
        for label,k in [("separation",[.35,.60,.90,1.20001]),("ratio",[.20,.35,.60,1.00001])]:
            out[label] = [stats([r for r in independent if low<=r[label]<high]) for low,high in zip(k,k[1:])]
        for label,fn in [("field",lambda v:v["field"]),("early",lambda v:v["field"][:2]),
                         ("late",lambda v:v["field"][-2:])]:
            out["omit_"+label] = {f:stats([r for r in independent if fn(r)!=f])
                                  for f in sorted({fn(r) for r in independent})}
        data[f"{role}_{depth:.2f}"] = out
    main = [data[role+"_0.28"]["distinct"] for role in ROLES]
    wrong = sum(r["outcome"] in ROLES and (r["depth"]==0 or
                (r["component"]=="bright" and r["outcome"]=="alternative")) for r in results)
    decision = wrong==0 and all(a["fields"]>=3 and a["correct"]*2>=a["n"] for a in main)
    return dict(trials=data,wrong_null_or_bright=wrong,passes=decision)


def build():
    rows = comparison()
    noise = scales(rows)
    sigma = {d:max(v.values()) for d,v in noise.items()}
    bank = donors(rows)
    results = []
    for (f,c,d),v in sorted(rows.items()):
        if d!="early" or not paired(v):
            continue
        meta,parts,xy = prepare(rows,bank,f,c,sigma)
        for role,depth in itertools.product(ROLES,DEPTHS):
            results.append(trial(meta,parts,xy,sigma,role,depth))
    assert len(results)==320
    coverage = Counter(r["eligibility"] for r in results if r["component"]=="bright" and not r["depth"])
    info = dict(scales=noise,cutoffs={d:5*x for d,x in sigma.items()},coverage=dict(coverage),**summarize(results))
    return results,info


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    results,info = build()
    buf = io.StringIO()
    columns = list(dict.fromkeys(k for r in results for k in r))
    w = csv.DictWriter(buf,fieldnames=columns,lineterminator="\n")
    w.writeheader()
    w.writerows(results)
    for name,s in [("recovery.csv",buf.getvalue()),("recovery.json",json.dumps(info,indent=2,allow_nan=False)+"\n")]:
        path = HERE/name
        if args.check:
            assert path.read_text()==s
        else:
            path.write_text(s,encoding="utf-8",newline="\n")
    print("cutoffs",info["cutoffs"],"coverage",info["coverage"])
    for key,v in info["trials"].items():
        print(key,v["distinct"])
    print("wrong null or bright",info["wrong_null_or_bright"],"passes",info["passes"])
