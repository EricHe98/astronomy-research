"""Fetch published astrometry only. The Kepler offsets are literature priors, never new transits."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import csv
import time

import numpy as np
import pandas as pd
import requests

from census import CACHE,HERE,OFFSET,VIZ,table,write

GCOLS="Source,RA_ICRS,DE_ICRS,e_RA_ICRS,e_DE_ICRS,pmRA,pmDE,e_pmRA,e_pmDE,Plx,e_Plx,RUWE,Gmag,BP-RP"
DR25="select kepid,kepoi_name,"+OFFSET+" from q1_q17_dr25_koi order by kepid,kepoi_name"


def get(r):
    path=CACHE/"gaia"/f"{r.kepid}.tsv"
    radius=32 if r.kepid==6278762 else 8  # Kepler-444 moves beyond 8 arcsec.
    params={"-source":"I/355/gaiadr3","-c.rs":str(radius),"-out":GCOLS,"-c":f"{r.ra:.7f} {r.dec:.7f}"}
    def valid(text):
        return ("#ERROR" not in text and "QUERY_STATUS=ERROR" not in text and
                "#Column\tSource" in text and "VizieR" in text and f"-c.rs={radius}" in text)
    if not path.exists() or not valid(path.read_text(encoding="utf8",errors="replace")):
        for i in range(4):
            try:
                server=VIZ if i%2==0 else "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"
                a=requests.get(server,params=params,timeout=65)
                a.raise_for_status()
                if not valid(a.text):
                    raise ValueError("VizieR response error")
                path.write_bytes(a.content)
                break
            except (ValueError,requests.RequestException):
                if i==3:
                    raise
                time.sleep(2**i)
    lines=[l for l in path.read_text(encoding="utf8",errors="replace").splitlines() if l.strip() and not l.startswith("#")]
    stars=[{k:v.strip() for k,v in u.items()} for u in csv.DictReader(lines,delimiter="\t")][2:]
    for v in stars:
        v.update(kepid=r.kepid)
        assert np.hypot((float(v["RA_ICRS"])-r.ra)*np.cos(np.deg2rad(r.dec)),float(v["DE_ICRS"])-r.dec)*3600<radius+.01
    return stars,dict(kepid=r.kepid,radius=radius,center=params["-c"],n=len(stars),sha256=sha256("\n".join(lines).encode()).hexdigest())


if __name__=="__main__":
    (CACHE/"gaia").mkdir(exist_ok=True,parents=True)
    t=pd.read_csv(HERE/"population.csv")
    confirm=t[t.koi_disposition=="CONFIRMED"]
    p=confirm.drop_duplicates("kepid")
    d=table("offsets.csv",DR25)
    assert len(d)==8054 and d.kepoi_name.is_unique
    prior=d[d.kepoi_name.isin(confirm.kepoi_name)]
    assert len(prior)==confirm.kepoi_name.nunique()
    write(prior,"dr25")
    with ThreadPoolExecutor(4) as pool:
        outputs=list(pool.map(get,p.itertuples()))
    stars=pd.DataFrame([s for l,_ in outputs for s in l])
    write(stars,"gaia")
    write(pd.DataFrame([r for _,r in outputs]),"cones")
    print("Kepler signals",len(prior),"Gaia cones",len(outputs),"rows",len(stars))
