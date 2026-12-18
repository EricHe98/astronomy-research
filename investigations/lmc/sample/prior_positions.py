"""Historical OGLE positions and direct phase-window checks for the entire sample."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import time

import numpy as np
import requests
from places import CACHE,HERE,cohort,read
from optical import VIZIER,coord

SOURCE = "J/AcA/66/421"


def former(r):
    name=r["ogle"]
    ra,dec=coord(dict(ra=r["ra_hms"],dec=r["dec_dms"]))
    query={"-source":SOURCE,"-c":f"{ra:.8f} {dec:.8f}","-c.rs":20,"-out.all":1,"-out.max":500}
    path=CACHE/"old_ogle"/(name+".tsv")
    if not path.exists():
        for attempt in range(4):
            try:
                reply=requests.get(VIZIER,params=query,timeout=60)
                reply.raise_for_status()
                text=reply.content.decode(errors="replace")
                if "#ERROR" in text or "#RESOURCE=" not in text:
                    raise ValueError("Invalid VizieR response")
                path.write_bytes(reply.content)
                break
            except (ValueError,requests.RequestException):
                if attempt==3:
                    raise
                time.sleep(2**(attempt+1))
    lines=[s for s in path.read_text(encoding="utf-8",errors="replace").splitlines()
           if s.strip() and not s.startswith("#")]
    table=list(csv.DictReader(lines,delimiter="\t"))[2:]
    assert len(table)<500
    matches=[{k:v.strip() for k,v in row.items()} for row in table if row["Star"].strip()==name]
    assert len(matches)<=1
    query_meta=dict(centre=query["-c"],rows=len(table),sha256=hashlib.sha256("\n".join(lines).encode()).hexdigest())
    if not matches:
        return dict(status="no_same_ID_in_cone",**query_meta)
    old=matches[0]
    pos=coord(dict(ra=old["RAJ2000"],dec=old["DEJ2000"]))
    de=(pos[0]-ra)*3600*np.cos(np.deg2rad(dec))
    dn=(pos[1]-dec)*3600
    return dict(status="matched",east=round(float(de),4),north=round(dn,4),sep=round(float(np.hypot(de,dn)),4),
                label=old["OGLEIV"],period=old["Per"],depth=old["Depth"],**query_meta)


def direct(r,sha):
    path=CACHE/"I"/(r["ogle"]+".dat")
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    t,m,s=np.loadtxt(path).T
    ok=np.isfinite(t+m+s)&(s>0)&(s<.5)&(abs(m-float(r["I_max"]))<2.5)
    t,m=t[ok],m[ok]
    phase=abs(((t-float(r["epoch_hjd"]))/float(r["period_days"])+.5)%1-.5)
    day=np.floor(t).astype(int)
    out=dict(last_hjd=round(float(np.max(t)),4))
    for tag,select in [("eclipse",phase<.04),("base",(phase>.15)&(phase<.35))]:
        nights=np.unique(day[select])
        values=[np.median(m[select&(day==d)]) for d in nights]
        out[tag+"_nights"]=len(values)
        out[tag+"_I"]=round(float(np.median(values)),4) if values else ""
    return out


def build():
    rows=cohort()
    catalog={s.split()[0]:s for s in read("ident.dat") if s.strip()}
    expected=json.loads((HERE.parent/"coverage.json").read_text())["sha256"]["ident.dat"]
    assert hashlib.sha256((CACHE/"ident.dat").read_bytes()).hexdigest()==expected
    phot={r["id"]:r["sha256"] for r in json.loads((HERE.parent/"optical.json").read_text())["targets"]}
    (CACHE/"old_ogle").mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(3) as pool:
        for r,prior in zip(rows,pool.map(former,rows),strict=True):
            name=r["ogle"]
            out=dict(ogle=name,role=r["role"],current_IV=catalog[name][49:65].strip(),
                     current_III=catalog[name][66:81].strip(),current_period=r["period_days"],
                     current_depth=r["depth_I_mag"],**direct(r,phot[name]))
            for key in ("status","label","period","depth","east","north","sep","centre","rows","sha256"):
                out["old_"+key]=prior.get(key,"")
            yield out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    data=list(build())
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=list(data[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(data)
    path=HERE/"prior_positions.csv"
    if args.check:
        assert path.read_text()==buf.getvalue()
    else:
        path.write_text(buf.getvalue(),encoding="utf-8",newline="\n")
    for r in data:
        print(r["ogle"][-5:],r["old_status"],r["old_sep"],r["old_label"]==r["current_IV"],
              r["eclipse_nights"],r["base_nights"])
