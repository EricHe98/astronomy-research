"""Tabulate nearby Gaia sources and literature detections before using transit images."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import math
import time

import requests
from footprints import CACHE, OUT, save

VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GCOLS = "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,e_Plx,RUWE,Gmag,BP-RP"
GPARAM = {"-source":"I/355/gaiadr3","-c.rs":6,"-out":GCOLS}
FPARAM = {"-source":"J/AJ/153/71/table8","-out.all":1,"-out.max":50000}


def targets():
    rows = json.loads((OUT/"sample.json").read_text())["systems"]
    return {int(r["signals"][0]["kepoi_name"][1:6]):r for r in rows if len(r["frames"])>=2}


def get_rows(name, params, key):
    path = CACHE/name
    if not path.exists():
        for attempt in range(4):
            try:
                r = requests.get(VIZIER,params=params,timeout=40)
                r.raise_for_status()
                if key+"\t" not in r.text or "#ERROR" in r.text:
                    raise ValueError("Missing catalog columns or service error")
                path.write_bytes(r.content)
                break
            except (requests.RequestException, ValueError):
                if attempt==3:
                    raise
                time.sleep(2**(attempt+1))
    rows = [s for s in path.read_text(encoding="utf-8",errors="replace").splitlines()
            if s.strip() and not s.startswith("#")]
    data = [{k:v.strip() for k,v in r.items()} for r in csv.DictReader(rows,delimiter="\t")][2:]
    # VizieR prepends a timestamp and query ID. Hash the returned table separately.
    digest = hashlib.sha256("\n".join(rows).encode()).hexdigest()
    return data,digest


def gaia(item):
    koi,system = item
    a = system["signals"][0]
    p = GPARAM | {"-c":a["ra"]+" "+a["dec"]}
    rows,digest = get_rows("gaia/"+system["kepid"]+".tsv",p,"Source")
    stars = []
    for r in rows:
        east = 3600*(float(r["RA_ICRS"])-float(a["ra"]))*math.cos(math.radians(float(a["dec"])))
        north = 3600*(float(r["DE_ICRS"])-float(a["dec"]))
        if math.hypot(east,north)>6.001:
            raise ValueError("Cone search did not return matching coordinates")
        stars.append(r | dict(east=east,north=north))
    stars.sort(key=lambda r:math.hypot(r["east"],r["north"]))
    return dict(koi=koi,kic=system["kepid"],center=p["-c"],sha256=digest,gaia=stars)


def main():
    (CACHE/"gaia").mkdir(exist_ok=True,parents=True)
    table,sha = get_rows("furlan.tsv",FPARAM,"recno")
    systems = targets()
    with ThreadPoolExecutor(2) as pool:
        data = list(pool.map(gaia,systems.items()))
    for d in data:
        d["imaging"] = [{k:v for k,v in r.items() if v} for r in table if int(r["KOI"])==d["koi"]]
    counts = dict(total=len(data),gaia=sum(bool(d["gaia"]) for d in data),
                  several=sum(len(d["gaia"])>=2 for d in data),prior=sum(bool(d["imaging"]) for d in data))
    print(counts)
    save(OUT/"neighbors.json",dict(service=VIZIER,gaia=GPARAM,furlan=FPARAM,furlan_sha256=sha,
                                   furlan_rows=len(table),counts=counts,targets=data))


if __name__=="__main__":
    main()
