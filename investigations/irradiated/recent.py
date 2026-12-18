"""Check every reflection/HW entry of He et al. Table 1 separately for overlap."""
from hashlib import sha256
import json
import re
import numpy as np
import pandas as pd
import pypdf
import requests
import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.mast import MastMissions
from preflight import C,HERE,save,optical


def main():
    path=C/"2509.17056.pdf"
    if not path.exists():
        r=requests.get("https://arxiv.org/pdf/2509.17056",timeout=100)
        r.raise_for_status()
        path.write_bytes(r.content)
    text=pypdf.PdfReader(str(path)).pages[4].extract_text()
    rows=[]
    for line in text.splitlines():
        if re.match(r"^\d+\.\d+ ",line) and re.search(r" (Reflection|HW-Vir) ",line):
            parts=line.split()
            rows.append(dict(key="TIC"+parts[-4],group=parts[-3],ra=float(parts[0]),
                             dec=float(parts[1]),period_hr=float(parts[-2])))
    a=pd.DataFrame(rows)
    assert len(a)==6
    t=pd.read_csv(HERE/"sample.csv")
    ap=SkyCoord(a.ra,a.dec,unit="deg")
    idx,sep,_=ap.match_to_catalog_sky(SkyCoord(t.ra,t.dec,unit="deg"))
    a["nearest_key"]=t.key.to_numpy()[idx]
    a["separation_arcsec"]=sep.arcsec
    a["same_id"]=a.key.isin(t.key)
    a["prior_period_hr"]=a.key.map(t.set_index("key").period_hr)
    assert np.array_equal(a.same_id,a.separation_arcsec<10)
    a["tess_eb"]=a.key.isin(optical()[0].key)
    f=C/"he-roman.json"
    if not f.exists():
        q=MastMissions(mission="roman_wfi").query_region(coordinates=list(ap),radius=10*u.arcsec,
                 exposure_type="WFI_IMAGE",select_cols=["program","detector","optical_element","exposure_start_time"],
                 limit=45000)
        f.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    hits=json.loads(f.read_text())
    if hits:
        raise RuntimeError("Follow-up field requires polygon matching")
    a["detectors"]=0
    print(a.round(5).to_string(index=False))
    save(a,"recent")
    (HERE/"recent_sources.json").write_text(json.dumps(dict(pdf=sha256(path.read_bytes()).hexdigest(),
           hits=len(hits),same=int(a.same_id.sum())),indent=2)+"\n")


if __name__=="__main__":
    main()
