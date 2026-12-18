"""Summarize every control attempt with dependence handled at sky-field level."""
import argparse
from collections import Counter
import csv
import io
import json
from itertools import product

import numpy as np
from places import HERE,EPOCHS
from control_measure import OUT,GAIA,centres
from subtraction import BANDS,FLOOR


def quant(v,q=.95):
    return float(np.quantile(v,q)) if len(v) else None


def scalar(x):
    return "" if x is None else round(x,7)


def summarize(rows,rng):
    keys=sorted(set(r["field"] for r in rows))
    detectors=sorted(set(r["detector"] for r in rows))
    fields={key:[r["absolute"] for r in rows if r["field"]==key] for key in keys}
    vals=[v for key in keys for v in fields[key]]
    block=[]
    if len(fields)>1:
        for chosen in rng.integers(0,len(keys),size=(2000,len(keys))):
            block.append(quant([v for i in chosen for v in fields[keys[i]]]))
    tests=[]
    for detector in [None]+detectors:
        kept=[r for r in rows if r["detector"]!=detector]
        ext=quant([r["absolute"] for r in kept])
        count=len(set(r["field"] for r in kept))
        tests.append(dict(omit=detector,n=len(kept),fields=count,p95=ext,
            enough=bool(len(kept)>=20 and count>=5),below=bool(ext is not None and ext<.05)))
    return dict(n=len(rows),fields=len(keys),detectors=len(detectors),
                abs_p95=quant(vals),loss_p95=quant([r["loss"] for r in rows]),
                gain_p95=quant([r["gain"] for r in rows]),n_ge05=sum(v>=.05 for v in vals),
                block_p95=[quant(block,.025),quant(block,.975)],tests=tests,
                passed=all(t["enough"] and t["below"] for t in tests))


def flat(field,date,entry):
    result=dict(field=field,date=date,detector=field.split("-")[EPOCHS.index(date)],
                centre=entry["id"],east=entry["xy"][0],north=entry["xy"][1],G=entry["G"],
                status=entry["status"],band=entry.get("band"),coverage=scalar(entry.get("coverage")),
                peak=scalar(entry.get("peak")),bright_e="",bright_n="",crowded="",neighbor_count="",
                neighbor_max_ratio="",neighbor_separation="")
    if "peak" in entry:
        result["bright_e"],result["bright_n"]=map(scalar,entry["bright"])
        nb=entry["neighbors"]
        result.update(crowded=int(bool(nb)),neighbor_count=len(nb))
        if nb:
            result.update(neighbor_max_ratio=scalar(nb[0][0]),
                          neighbor_separation=scalar(float(np.linalg.norm(np.subtract(nb[0][1:],entry["bright"])))))
    for sign in ("loss","gain"):
        m=entry.get(sign)
        for key in ["","_e","_n","_offset","_from_alternative","_displaced"]:
            result[sign+key]=""
        if m:
            result[sign]=m["fraction"]
            result[sign+"_e"],result[sign+"_n"]=map(scalar,m["position"])
            result[sign+"_offset"]=scalar(m["offset"])
            result[sign+"_from_alternative"]=scalar(m["closest_alternative"])
            result[sign+"_displaced"]=int(m["displaced"])
    result["absolute"]=max(abs(result["loss"]),abs(result["gain"])) if entry["status"]=="ok" else ""
    return result


def fields_and_rows(inputs):
    rows=[]
    frames=[]
    field_checks=[]
    pair_checks=[]
    for field in sorted(GAIA):
        paired={}
        stats=dict(field=field)
        for date in EPOCHS:
            data=inputs[field,date]
            assert data["field"]==field and data["epoch"]==date
            assert {t["id"] for t in data["entries"]}=={r[0] for r in centres(GAIA[field])}
            assert len(data["frames"])==16
            ties=[]
            for frame in data["frames"]:
                fit=frame["tie"]
                refs=fit["residual"] if fit else []
                ties.extend(refs)
                frames.append(dict(field=field,date=date,index=frame["index"],role=frame["role"],
                    stars=len(refs),east=scalar(fit["shift"][0]) if fit else "",
                    north=scalar(fit["shift"][1]) if fit else "",p95=scalar(quant(refs)),
                    masked=scalar(fit["missing"]) if fit else "",
                    reference_radii=json.dumps(refs,separators=(",",":"))))
            stats[date+"_p95"]=quant(ties)
            for entry in data["entries"]:
                row=flat(field,date,entry)
                rows.append(row)
                paired.setdefault(row["centre"],{})[date]=row
        shifts=[]
        switches=[]
        for name,items in paired.items():
            a,b=[items[ep] for ep in EPOCHS]
            if not a["status"]==b["status"]=="ok":
                continue
            def offset(key):
                return float(np.hypot(a[key+"_e"]-b[key+"_e"],a[key+"_n"]-b[key+"_n"]))
            dr=offset("bright")
            # A shift by at least half the minimum tested separation is a possible
            # switch of identity. Keep the events explicitly and show both p95s.
            (switches if dr>=.175 else shifts).append(dr)
            pair=dict(field=field,centre=name,bright_shift=scalar(dr),switch=int(dr>=.175))
            for sign in ["loss","gain"]:
                delta=offset(sign)
                pair[sign+"_shift"]=scalar(delta)
                pair[sign+"_repeat"]=int(a[sign+"_displaced"] and b[sign+"_displaced"] and delta<=.10)
            pair_checks.append(pair)
        stats.update(nmatched=len(shifts),nswitch=len(switches),matched_p95=quant(shifts),
                     all_p95=quant(shifts+switches))
        limits=[stats[k] for k in ("early_p95","late_p95","matched_p95")]
        stats["floor"]=max([FLOOR]+limits) if all(v is not None for v in limits) else None
        stats["pass"]=bool(stats["floor"] is not None and stats["floor"]<.1 and len(shifts)>=5)
        field_checks.append(stats)
    return rows,frames,field_checks,pair_checks


def score(inputs):
    rows,frames,fields,pairs=fields_and_rows(inputs)
    valid=[r for r in rows if r["status"]=="ok"]
    rng=np.random.default_rng(10181218)
    bins={}
    for band,lo,hi in BANDS:
        for crowded in [0,1]:
            key=band+("_pair" if crowded else "_single")
            bins[key]={}
            for ep in EPOCHS:
                subset=[r for r in valid if r["date"]==ep and r["band"]==band and r["crowded"]==crowded]
                bins[key][ep]=summarize(subset,rng)
            bins[key]["pass"]=all(bins[key][ep]["passed"] for ep in EPOCHS)
    status={ep:dict(Counter(r["status"] for r in rows if r["date"]==ep)) for ep in EPOCHS}
    out=dict(registered=sum(f["stars"]>0 for f in frames),counts=status,astrometry=fields,bins=bins,
             comparable=len(pairs),switches=sum(p["switch"] for p in pairs))
    for sign in ["loss","gain"]:
        out[sign+"_displaced"]=sum(r[sign+"_displaced"] for r in valid)
        out[sign+"_repeat"]=sum(r[sign+"_repeat"] for r in pairs)
    return dict(control_windows=rows,control_registration=frames,control_pairs=pairs),out


def output(products,summary,check):
    for name,rows in products.items():
        buf=io.StringIO()
        w=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        path=HERE/(name+".csv")
        if check:
            assert path.read_text()==buf.getvalue()
        else:
            path.write_text(buf.getvalue(),encoding="utf-8",newline="\n")
    path=HERE/"control_decision.json"
    if check:
        assert json.loads(path.read_text())==summary
    else:
        path.write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    inputs={(key,ep):json.loads((OUT/(key+"_"+ep+".json")).read_text())
            for key,ep in product(GAIA,EPOCHS)}
    products,s=score(inputs)
    output(products,s,args.check)
    print("registration",s["registered"],s["counts"])
    print("fields meeting position rule",sum(t["pass"] for t in s["astrometry"]),"of",len(s["astrometry"]))
    print("comparable",s["comparable"],"switches",s["switches"],"displaced",s["loss_displaced"],"repeat",s["loss_repeat"])
    for key,v in s["bins"].items():
        print(key,v["pass"],[(ep,v[ep]["n"],scalar(v[ep]["abs_p95"]),v[ep]["passed"]) for ep in EPOCHS])
