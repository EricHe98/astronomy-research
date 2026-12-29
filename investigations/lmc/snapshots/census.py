"""Optical census and F146 footprint counts only. No Roman magnitudes or fluxes."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import requests
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
CACHE=HERE.parents[2]/"data/cache/lmc"
RR=CACHE/"rr"
OGLE="https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/rrlyr/"
COLS=["program","detector","optical_element","productLevel","exposure_start_time","ra","dec"]
CATS=["ident.dat","RRab.dat","RRc.dat","remarks.txt"]
PROGRAMS=["1018","1041","1008","1006"]


def fetch():
    from astroquery.mast import MastMissions
    RR.mkdir(parents=True,exist_ok=True)
    for n in CATS:
        if not (RR/n).exists():
            r=requests.get(OGLE+n,timeout=90)
            r.raise_for_status()
            (RR/n).write_bytes(r.content)
    for prog in PROGRAMS:
        path=target(prog)
        if path.exists():
            continue
        cols=COLS[:-2] if prog=="1018" else COLS
        filters={} if prog=="1018" else dict(optical_element="F146")
        query=MastMissions(mission="roman_wfi").query_criteria(program=prog,exposure_type="WFI_IMAGE",
                select_cols=cols,limit=40000,**filters)
        assert 0<len(query)<40000
        path.write_text(json.dumps([{k:str(v[k]) for k in query.colnames} for v in query]))


def target(prog):
    return CACHE/"geometry.json" if prog=="1018" else RR/(prog+".json")


def unit(ra,dec):
    a,b=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],axis=-1)


def catalogue():
    rows={}
    for n in ["RRab","RRc"]:
        for v in (RR/(n+".dat")).read_text(encoding="utf-8",errors="replace").splitlines():
            if not v.strip():
                continue
            name=v[:20]
            rows[name]=dict(ogle=name,mode=n,I=v[22:28].strip(),V=v[29:35].strip(),
                period=v[37:46].strip(),period_error=v[47:56].strip(),maximum=v[58:68].strip(),
                amplitude=v[70:75].strip())
    flags={v.split()[0] for v in (RR/"remarks.txt").read_text(errors="replace").splitlines() if v.strip()}
    result=[]
    for line in (RR/"ident.dat").read_text(errors="replace").splitlines():
        name=line[:20]
        if name not in rows:
            continue
        h,m,s=map(float,line[28:39].split(":"))
        d,u,v=map(float,line[40:51].split(":"))
        ra,dec=15*(h+m/60+s/3600),d+np.copysign(u/60+v/3600,d)
        r=rows[name]
        try:
            drift=abs(2461375.-2450000-float(r["maximum"]))*float(r["period_error"])/float(r["period"])**2
        except ValueError:
            drift=None
        result.append(dict(**r,ra=round(ra,8),dec=round(dec,8),remark=int(name in flags),
                           formal_drift_cycles="" if drift is None else round(drift,6)))
    assert len(result)==len(rows)==len({r["ogle"] for r in result})
    return result


def coverage(rows):
    points=unit(np.array([r["ra"] for r in rows]),np.array([r["dec"] for r in rows]))
    tree=cKDTree(points)
    inventory={}
    hits={}
    for prog in PROGRAMS:
        data=json.loads(target(prog).read_text())
        data=sorted((r for r in data if r["optical_element"]=="F146"),key=lambda v:v["fileSetName"])
        assert len(data)==len({r["fileSetName"] for r in data})<40000
        digest=hashlib.sha256()
        n4=Counter()
        for r in data:
            for prop in ["fileSetName","s_region","productLevel","exposure_start_time"]:
                digest.update((r[prop]+"\n").encode())
            if "4" not in r["productLevel"].replace(" ","").split(","):
                continue
            date=r["exposure_start_time"][:10]
            label="early" if prog=="1018" and date=="2026-11-17" else ("late" if prog=="1018" else prog)
            n4[date]+=1
            vertices=np.fromstring(r["s_region"].removeprefix("POLYGON ICRS "),sep=" ").reshape(4,2)
            sky=unit(*vertices.T)
            centre=sky.mean(axis=0)
            normals=np.cross(sky,np.roll(sky,-1,axis=0))
            normals/=np.linalg.norm(normals,axis=1)[:,None]
            normals*=np.sign(normals@centre)[:,None]
            idx=np.asarray(tree.query_ball_point(centre,np.max(np.linalg.norm(sky-centre,axis=1))+.0001),int)
            keep=(points[idx]@normals.T).min(axis=1)>np.sin(np.deg2rad(5./3600))
            for j in idx[keep]:
                hits.setdefault(int(j),{}).setdefault(label,Counter())[r["detector"]]+=1
        inventory[prog]=dict(files=len(data),level4_by_date=dict(n4),sha256=digest.hexdigest())
    result=[]
    for j,d in sorted(hits.items(),key=lambda pair:rows[pair[0]]["ogle"]):
        if not ("early" in d or "late" in d):
            continue
        entry=dict(rows[j])
        for label in ("early","late","1041","1008","1006"):
            values=d.get(label,Counter())
            entry["n_"+label]=sum(values.values())
            entry["det_"+label]="|".join(f"{k}={v}" for k,v in sorted(values.items()))
        result.append(entry)
    return inventory,result


def main(args):
    if args.fetch:
        fetch()
    sample=catalogue()
    inv,ledger=coverage(sample)
    proof={n:hashlib.sha256((RR/n).read_bytes()).hexdigest() for n in CATS}
    info=dict(ogle=OGLE,hashes=proof,parent=dict(Counter(r["mode"] for r in sample)),programs=inv)
    for mode in ["RRab","RRc"]:
        members=[v for v in ledger if v["mode"]==mode]
        both=[v for v in members if min(v["n_early"],v["n_late"])>0]
        error=[v["formal_drift_cycles"] for v in both if v["formal_drift_cycles"]!=""]
        print(mode,"any",len(members),"both",len(both),"median formal phase uncertainty",round(float(np.median(error)),4))
        print("overlap 1041 1008 1006",*[sum(v["n_"+p]>0 for v in both) for p in PROGRAMS[1:]],
              "all",sum(all(v["n_"+p]>0 for p in PROGRAMS[1:]) for v in both))
        print("at least 150/500 epochs",sum(v["n_early"]>=150 and v["n_late"]>=500 for v in both),
              "no remark and sigma < 0.05",sum(not v["remark"] and v["formal_drift_cycles"]!="" and
                       v["formal_drift_cycles"]<.05 for v in both))
    buf=io.StringIO()
    writer=csv.DictWriter(buf,fieldnames=list(ledger[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(ledger)
    for n,txt in [("optical_parent.csv",buf.getvalue()),("input_census.json",json.dumps(info,indent=2)+"\n")]:
        if args.check:
            assert (HERE/n).read_text()==txt
        else:
            (HERE/n).write_text(txt,encoding="utf-8",newline="\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--fetch",action="store_true")
    p.add_argument("--check",action="store_true")
    main(p.parse_args())
