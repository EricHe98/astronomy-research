"""Retrieve simultaneous aperture columns at the original 18 positions."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time
import requests
import pandas as pd
from preflight import save
from wise_fetch import DIR,GATOR,cone,stars

FIELDS="ra,dec,mjd,scan_id,frame_num,"+",".join(
    f"w{b}{col}_{i}" for b in [1,2] for i in [1,2,3] for col in ["mag","sigm","flg"])


def fetch(row):
    path=DIR/(row.Source+"-ap.txt")
    for attempt in range(3):
        try:
            pos=f"{row.RA_ICRS:.7f} {row.DE_ICRS:+.7f}"
            if not path.exists():
                r=requests.get(GATOR,params=cone("neowiser_p1bs_psd",FIELDS,pos),timeout=240)
                r.raise_for_status()
                if "w2flg_3" not in r.text or "error" in r.text[:240].lower():
                    raise ValueError(r.text[:240])
                path.write_bytes(r.content)
            raw=path.read_bytes()
            body=b"\n".join(sorted(l.strip() for l in raw.splitlines() if l.strip() and not l.startswith(b"\\")))
            return dict(source=row.Source,sha256=sha256(body).hexdigest())
        except (ValueError,requests.RequestException) as exc:
            if attempt==2:
                raise
            time.sleep(2**attempt)


if __name__=="__main__":
    DIR.mkdir(parents=True,exist_ok=True)
    controls,target=stars("F213")
    with ThreadPoolExecutor(3) as pool:
        rows=[]
        for i,r in enumerate(pool.map(fetch,pd.concat([target,controls]).itertuples()),1):
            rows.append(r)
            print(i,flush=True)
    save(pd.DataFrame(rows),"aperture_files")
