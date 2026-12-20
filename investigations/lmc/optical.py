"""Retrieve public OGLE I photometry and Gaia DR3 neighborhoods for the frozen list."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import time

from astropy.coordinates import SkyCoord
import numpy as np
import requests
from coverage import CACHE, HERE, OGLE

VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GAIA = {"-source":"I/355/gaiadr3","-c.rs":8,"-out.max":500,
        "-out":"Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,e_Plx,RUWE,Gmag,BP-RP"}


def sample():
    return json.loads((HERE/"coverage.json").read_text())["individuals"]


def save(name,table):
    # Missing values on a vetoed image must remain missing in the released data.
    def clean(item):
        if isinstance(item,dict):
            return {k:clean(v) for k,v in item.items()}
        if isinstance(item,(list,tuple)):
            return [clean(x) for x in item]
        if isinstance(item,float) and not np.isfinite(item):
            return None
        return item
    (HERE/name).write_text(json.dumps(clean(table),indent=2,allow_nan=False)+"\n",encoding="utf-8")


def fetch(path,url,params=None):
    if not path.exists():
        path.parent.mkdir(parents=True,exist_ok=True)
        for attempt in range(4):
            try:
                r = requests.get(url,params=params,timeout=40)
                r.raise_for_status()
                if params and ("Source\t" not in r.text or "#ERROR" in r.text):
                    raise ValueError("Check VizieR response")
                if not params and not r.content.startswith(b"24"):
                    raise ValueError("Check photometry format")
                path.write_bytes(r.content)
                break
            except (ValueError,requests.RequestException):
                if attempt==3:
                    raise
                time.sleep(2**(attempt+1))
    return path.read_bytes()


def coord(row):
    c = SkyCoord(row["ra"],row["dec"],unit=("hourangle","deg"))
    return c.ra.deg,c.dec.deg


def targets(row):
    name = row["id"]
    url = OGLE+"phot/I/"+name+".dat"
    photo = fetch(CACHE/"I"/(name+".dat"),url)
    ra,dec = coord(row)
    center = f"{ra:.9f} {dec:.9f}"
    gaia = fetch(CACHE/"gaia"/(name+".tsv"),VIZIER,GAIA|{"-c":center})
    lines = [s for s in gaia.decode(errors="replace").splitlines() if s.strip() and not s.startswith("#")]
    rows = list(csv.DictReader(lines,delimiter="\t"))[2:]
    for r in rows:
        for k in r:
            r[k] = r[k].strip()
        r["E"] = (float(r["RA_ICRS"])-ra)*3600*np.cos(np.deg2rad(dec))
        r["N"] = (float(r["DE_ICRS"])-dec)*3600
        r["r"] = np.hypot(r["E"],r["N"])
        if r["r"]>8.002:
            raise ValueError("Wrong Gaia cone")
    rows.sort(key=lambda r:r["r"])
    return dict(id=name,I=url,sha256=hashlib.sha256(photo).hexdigest(),n=len(photo.splitlines()),
                center=center,gaia_table_hash=hashlib.sha256("\n".join(lines).encode()).hexdigest(),
                count=len(rows),close=[r for r in rows if r["r"]<2.5])


if __name__=="__main__":
    with ThreadPoolExecutor(3) as pool:
        data = list(pool.map(targets,sample()))
    save("optical.json",dict(vizier=VIZIER,gaia_query=GAIA,targets=data))
    for r in data:
        print(r["id"][-5:],r["n"],r["count"],[(round(z["r"],2),z["Gmag"][:5]) for z in r["close"]])
