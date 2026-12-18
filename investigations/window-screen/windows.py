"""Rank opportunities from header times and footprints only. No source photometry."""
from pathlib import Path
import hashlib
import json

from astroquery.mast import MastMissions
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
CACHE=HERE.parents[1]/"data/cache/window-screen"
PROGS=["1054","1042","1087"]


def query(p):
    dest=CACHE/(p+".json")
    if not dest.exists():
        fields=["program","detector","optical_element","productLevel","exposure_start_time","ra","dec"]
        q=MastMissions(mission="roman_wfi").query_criteria(program=p,exposure_type="WFI_IMAGE",
                         optical_element="F146",select_cols=fields,limit=45000)
        assert 0<len(q)<45000
        dest.write_text(json.dumps([{k:str(r[k]) for k in q.colnames} for r in q]))
    return pd.DataFrame(json.loads(dest.read_text()))


def inventory(p):
    q=query(p).sort_values("fileSetName")
    assert len(q)<45000 and q.fileSetName.is_unique and (q.optical_element=="F146").all()
    fingerprint=hashlib.sha256()
    for v in q.itertuples():
        for col in ["fileSetName","s_region","productLevel","exposure_start_time"]:
            fingerprint.update((getattr(v,col)+"\n").encode())
    u=q[q.detector=="WFI01"].copy()
    assert len(q)==18*len(u)
    u["ts"]=pd.to_datetime(u.exposure_start_time,format="ISO8601")
    u=u.sort_values("ts")
    windows=[]
    for _,g in u.groupby((u.ts.diff()>pd.Timedelta("6 hours")).cumsum()):
        duration=(g.ts.max()-g.ts.min()).total_seconds()/3600
        windows.append(dict(first_utc=g.ts.min().isoformat(),last_utc=g.ts.max().isoformat(),
                       span_hours=round(duration,4),exposures=len(g),
                       level4=int(g.productLevel.str.contains("4").sum())))
    return dict(program=p,sha256=fingerprint.hexdigest(),files=len(q),exposures=len(u),
                calibrated_files=int(q.productLevel.str.contains("4").sum()),windows=windows)


if __name__=="__main__":
    CACHE.mkdir(parents=True,exist_ok=True)
    record={p:inventory(p) for p in PROGS}
    for p,v in record.items():
        print(p,v["files"],v["exposures"],v["calibrated_files"],len(v["windows"]),
              max(w["span_hours"] for w in v["windows"]))
    (HERE/"windows.json").write_text(json.dumps(record,indent=2)+"\n")
