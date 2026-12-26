"""Stage raw IRSA tables and hashes only. Photometry is read separately after clock selection."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time
import requests
import pandas as pd
from basics import C,HERE,sample,save
from metadata import GATOR
from ztf_inventory import TAP

NEO="ra,dec,mjd,scan_id,frame_num,nb,cc_flags,ph_qual,qual_frame,qi_fact,saa_sep,moon_masked"
OLD="ra,dec,mjd,source_id_mf,frame_id,nb,cc_flags,qi_fact,saa_sep,moon_masked"
for band in ("w1","w2"):
    NEO+=","+",".join(band+x for x in ("mpro","sigmpro","rchi2","sat","frtr"))
    OLD+=","+",".join(band+x for x in ("mpro_ep","sigmpro_ep","rchi2_ep"))



def fetch(a):
    ra,dec=a.RA_ICRS,a.DE_ICRS
    pos=f"{ra:.8f} {dec:+.8f}"
    req=dict(catalog="neowiser_p1bs_psd",spatial="Cone",objstr=pos,radius="5",radunits="arcsec",
             outfmt="1",selcols=NEO)
    sql=(f"SELECT {OLD} FROM allwise_p3as_mep WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
         f"CIRCLE('ICRS',{ra:.8f},{dec:.8f},0.00138888889))")
    items=[]
    for kind,service,params in [("neo",GATOR,req),
        ("old",TAP,dict(LANG="ADQL",REQUEST="doQuery",FORMAT="csv",QUERY=sql))]:
        f=C/((f"neo-{a.KIC}.tbl") if kind=="neo" else f"old-{a.KIC}.csv")
        for i in range(4):
            try:
                if not f.exists():
                    r=requests.get(service,params=params,timeout=(18,240))
                    r.raise_for_status()
                    if b"w1mpro" not in r.content[:16000].lower() or b"mjd" not in r.content[:16000].lower():
                        raise ValueError("missing columns")
                    f.write_bytes(r.content)
                raw=f.read_bytes()
                body=b"\n".join(sorted(l.strip() for l in raw.splitlines() if l.strip() and not l.startswith(b"\\")))
                items.append(dict(KIC=a.KIC,kind=kind,ra=ra,dec=dec,sha256=sha256(body).hexdigest()))
                break
            except (ValueError,requests.RequestException) as e:
                if i==3:
                    print(a.KIC,kind,type(e).__name__,flush=True)
                time.sleep(2**i)
    return items


if __name__=="__main__":
    t=sample()
    with ThreadPoolExecutor(2) as pool:
        rows=[]
        for i,records in enumerate(pool.map(fetch,t.itertuples()),1):
            rows.extend(records)
            if i%20==0:
                print(i,"of",len(t),"positions cached",flush=True)
    if len(rows)!=2*len(t):
        raise SystemExit("Missing inputs")
    save(pd.DataFrame(rows),"wise_files")
