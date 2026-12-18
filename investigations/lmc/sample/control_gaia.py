"""Gaia positions at the mid-date of the Roman control sequence."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import csv
import hashlib
import json

import numpy as np
from places import HERE, CACHE, dump
from optical import VIZIER, GAIA, fetch

QUERY=GAIA|{"-c.rs":15}


def cone(field):
    key,sky=field["key"],field["sky"]
    ra,dec=sky
    params=QUERY|{"-c":f"{ra:.9f} {dec:.9f}"}
    raw=fetch(CACHE/"control_gaia"/(key+".tsv"),VIZIER,params)
    lines=[s for s in raw.decode(errors="replace").splitlines() if s.strip() and not s.startswith("#")]
    rows=list(csv.DictReader(lines,delimiter="\t"))[2:]
    assert len(rows)<500
    catalog=[]
    for row in rows:
        item={k:v.strip() for k,v in row.items()}
        east=(float(item["RA_ICRS"])-ra)*np.cos(np.deg2rad(dec))*3600
        north=(float(item["DE_ICRS"])-dec)*3600
        assert np.hypot(east,north)<15.01
        if not item["Gmag"]:
            continue
        use=all(item[k] for k in ["pmRA","pmDE","RUWE"])
        if use:
            east+=.0109*float(item["pmRA"])
            north+=.0109*float(item["pmDE"])
        catalog.append([item["Source"],round(float(east),6),round(north,6),float(item["Gmag"]),
                        bool(use and float(item["RUWE"])<1.4)])
    return dict(field=key,n=len(rows),sha256=hashlib.sha256("\n".join(lines).encode()).hexdigest(),
                center=params["-c"],stars=catalog)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    fields=json.loads((HERE/"fields.json").read_text())["fields"]
    with ThreadPoolExecutor(3) as pool:
        out=dict(service=VIZIER,query=QUERY,columns=["Gaia DR3","E","N","G","reference"],
                 fields=list(pool.map(cone,fields)))
    for f in out["fields"]:
        print(f["field"],f["n"],"references",sum(r[4] for r in f["stars"]))
    if args.check:
        assert json.loads((HERE/"control_gaia.json").read_text())==out
    else:
        dump("control_gaia.json",out)
