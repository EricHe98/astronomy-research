"""Retrieve IRSA epoch lists. Stage W2 columns without inspecting them in the W1 test."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time
import requests
import pandas as pd
from preflight import HERE,CACHE,STAR,save
from roman_frames import stars
from infrared_times import GATOR,TAP,POINT,cone

DIR=CACHE/"wise"
NEO="ra,dec,mjd,scan_id,frame_num,nb,cc_flags,ph_qual,qual_frame,qi_fact,saa_sep,moon_masked"
OLD="ra,dec,mjd,source_id_mf,frame_id,nb,cc_flags,qi_fact,saa_sep,moon_masked"
for band in ("w1","w2"):
    NEO+=","+",".join(band+x for x in ("mpro","sigmpro","rchi2","sat","frtr"))
    OLD+=","+",".join(band+x for x in ("mpro_ep","sigmpro_ep","rchi2_ep"))


def fetch(star):
    ra,dec=star.RA_ICRS,star.DE_ICRS
    pos=f"{ra:.7f} {dec:+.7f}"
    req=cone("neowiser_p1bs_psd",NEO,pos)
    sql=(f"SELECT {OLD} FROM allwise_p3as_mep WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
         f"CIRCLE('ICRS',{ra:.7f},{dec:.7f},0.00138888889))")
    items=[]
    for kind,service,params in [("neo",GATOR,req),
        ("old",TAP,dict(LANG="ADQL",REQUEST="doQuery",FORMAT="csv",QUERY=sql))]:
        f=DIR/f"{star.Source}-{kind}.txt"
        for i in range(3):
            try:
                if not f.exists():
                    r=requests.get(service,params=params,timeout=(15,300))
                    r.raise_for_status()
                    if "w1mpro" not in r.text.lower() or "mjd" not in r.text.lower() or "error" in r.text[:100].lower():
                        raise ValueError(r.text[:120])
                    f.write_bytes(r.content)
                raw=f.read_bytes()
                # Date and temporary server path in the IPAC header vary per request.
                body=b"\n".join(sorted(l.strip() for l in raw.splitlines() if l.strip() and not l.startswith(b"\\")))
                items.append(dict(source=star.Source,kind=kind,ra=ra,dec=dec,sha256=sha256(body).hexdigest()))
                break
            except (ValueError,requests.RequestException) as e:
                if i==2:
                    print(star.Source,kind,str(e)[:140],flush=True)
                    items.append(dict(source=star.Source,kind=kind,error=type(e).__name__))
                time.sleep(2**i)
    return items


if __name__=="__main__":
    DIR.mkdir(exist_ok=True,parents=True)
    ctrl,target=stars("F213")
    stars_all=pd.concat([target,ctrl])
    with ThreadPoolExecutor(3) as pool:
        rows=[]
        for i,records in enumerate(pool.map(fetch,stars_all.itertuples()),1):
            rows.extend(records)
            if i==1 or i%4==0:
                print(i,"of",len(stars_all),"fields",flush=True)
    save(pd.DataFrame(rows),"wise_files")
    if any("error" in r for r in rows):
        raise SystemExit("Missing IRSA tables")
