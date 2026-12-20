"""Reconstruct the two OGLE catalogue associations without redistributing raw catalogues."""
import csv
import hashlib
import numpy as np
from optical import OGLE, VIZIER, CACHE, sample
from optical import coord,fetch,save
from coverage import read
from frames import FIELD

QUERY = {"-source":"J/AcA/66/421","-c":"079.82066667 -69.71405556","-c.rs":20,
         "-out.all":1,"-out.max":500}


def offset(pair,center):
    return (np.array(pair)-center)*np.array([np.cos(np.deg2rad(center[1])),1])*3600


def previous():
    path = CACHE/"prior2016.tsv"
    if not path.exists():
        import requests
        r = requests.get(VIZIER,params=QUERY,timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    text = [s for s in path.read_text(encoding="utf-8",errors="replace").splitlines()
            if s.strip() and not s.startswith("#")]
    rows = list(csv.DictReader(text,delimiter="\t"))[2:]
    old = {r["Star"].strip():{k:v.strip() for k,v in r.items()} for r in rows}
    tables = {}
    for name in FIELD:
        obs = old[name]
        new = next(z for z in sample() if z["id"]==name)
        eq = next(z for z in read("ecl.dat") if z.startswith(name))
        xpos = next(z for z in read("ident.dat") if z.startswith(name))
        prior = coord({"ra":obs["RAJ2000"],"dec":obs["DEJ2000"]})
        change = offset(prior,coord(new))
        vurl = OGLE+"phot/V/"+name+".dat"
        vdata = fetch(CACHE/"V"/(name+".dat"),vurl)
        tables[name] = dict(old=obs,current=dict(coord=coord(new),hjd=new["hjd"],period=new["period"],
                    I=new["I"],V=float(eq[27:33]),primary=new["depth"],secondary=float(eq[68:73]),
                    ogle4=xpos[49:65].strip(),ogle3=xpos[66:81].strip()),legacy_offset=change.tolist(),
                    V_source=vurl,V_sha256=hashlib.sha256(vdata).hexdigest())
    return dict(service=VIZIER,params=QUERY,table_sha256=hashlib.sha256("\n".join(text).encode()).hexdigest(),
                entries=tables)


if __name__=="__main__":
    save("catalog.json",previous())
