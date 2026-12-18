"""Retrieve only published catalogue parameters. No light curves or Roman science data."""
import json
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
import time
import requests
import pandas as pd
from bs4 import BeautifulSoup

HERE=Path(__file__).resolve().parent
C=HERE.parents[1]/"data/cache/kepler-eclipses"
ROOT="https://keplerebs.villanova.edu/overview/?k="


def record(kic):
    f=C/f"kebc-{kic}.json"
    if not f.exists():
        for attempt in range(3):
            try:
                r=requests.get(ROOT+str(kic),timeout=80)
                r.raise_for_status()
                blocks=BeautifulSoup(r.content,"html.parser").find_all("table")
                rows=[]
                for block in blocks:
                    if "pdepth" not in block.get_text():
                        continue
                    for tr in block.find_all("tr"):
                        cols=[" ".join(td.stripped_strings) for td in tr.find_all("td")]
                        if len(cols)>=11 and cols[0] in ["True","False"]:
                            rows.append(cols[:11])
                if not rows:
                    raise ValueError("no ephemeris "+str(kic))
                f.write_text(json.dumps(rows))
                break
            except (ValueError,requests.RequestException) as exc:
                if attempt==2:
                    return [dict(KIC=kic,error=str(exc)[:90])]
                time.sleep(2**attempt)
    raw=f.read_text()
    out=[]
    for fields in json.loads(raw):
        names=["per","per_err","epoch","epoch_err","pdepth","sdepth","pwidth","swidth","sep","morph"]
        o=dict(KIC=kic,in_catalog=fields[0]=="True",sha256=sha256(raw.encode()).hexdigest())
        o.update({n:pd.to_numeric(v,errors="coerce") for n,v in zip(names,fields[1:])})
        out.append(o)
    return out


def fetch(keys):
    C.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        t=pd.DataFrame([x for rows in pool.map(record,keys) for x in rows])
    if "error" in t:
        raise ValueError(t[t.error.notna()][["KIC","error"]].to_string(index=False))
    t.to_csv(HERE/"kepler_priors.csv",index=False,lineterminator="\n",float_format="%.12g")
    return t
