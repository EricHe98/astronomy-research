"""Recover only observation times and coordinates. Keep all epoch brightnesses unopened."""
import json
from hashlib import sha256
import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from astropy.time import Time
from preflight import CACHE,HERE,phase,save

GATOR="https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
TAP="https://irsa.ipac.caltech.edu/TAP/sync"
POINT="294.635918 +46.066407"


def cone(cat,fields,point=POINT,radius=5):
    return dict(catalog=cat,spatial="Cone",objstr=point,radius=str(radius),radunits="arcsec",
                outfmt="1",selcols=fields)


def download(path,url,params):
    if not path.is_file():
        r=requests.get(url,params=params,timeout=300)
        r.raise_for_status()
        if "mjd" not in r.text.lower() or "<html" in r.text[:300].lower():
            raise ValueError(r.text[:140])
        path.write_bytes(r.content)
    return path


def main():
    CACHE.mkdir(exist_ok=True,parents=True)
    path=download(CACHE/"neo-times.tbl",GATOR,cone("neowiser_p1bs_psd","ra,dec,mjd"))
    neo=Table.read(path,format="ascii.ipac").to_pandas()
    sql=("SELECT ra,dec,mjd FROM allwise_p3as_mep WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
         "CIRCLE('ICRS',294.635918,46.066407,0.00138888889))")
    path=download(CACHE/"allwise_p3as_mep-times.csv",TAP,
        dict(LANG="ADQL",REQUEST="doQuery",FORMAT="csv",QUERY=sql))
    old=pd.read_csv(path)
    audit={}
    for lab,d in [("allwise",old),("neowise",neo)]:
        t=d[["mjd","ra","dec"]].sort_values("mjd").copy()
        bjd,ph=phase(Time(t.mjd.to_numpy(),format="mjd",scale="utc"))
        valid=np.minimum(ph%.5,.5-ph%.5)>.055
        group=1+(t.mjd.diff()>30).cumsum()
        digest=sha256(t.to_csv(index=False,lineterminator="\n").encode()).hexdigest()
        audit[lab]=dict(n=len(t),unique=t.mjd.nunique(),first=t.mjd.min(),last=t.mjd.max(),
            outside=int(sum(valid)),epochs=group.value_counts().sort_index().to_list(),
            phase_counts=np.histogram(ph,np.linspace(0,1,11))[0].tolist(),sha256=digest)
    print(audit)
    (HERE/"time_audit.json").write_text(json.dumps(audit,indent=2)+"\n")


if __name__=="__main__":
    main()
