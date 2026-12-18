"""Time-only NEOWISE coverage at coordinates that pass either independent screen."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time
import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from preflight import HERE,C,save

SERVICE="https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"


def inspect(row):
    # Clock-screen matches have more accurate coordinates in the TESS EB release.
    ra,dec=(row.RAJ2000,row.DEJ2000) if row.clock_screen else (row.ra,row.dec)
    path=C/(row.key+"-times.tbl")
    for attempt in range(3):
        try:
            if not path.exists():
                r=requests.get(SERVICE,params=dict(catalog="neowiser_p1bs_psd",spatial="Cone",
                    objstr=f"{ra:.7f} {dec:+.7f}",radius="7",radunits="arcsec",
                    outfmt="1",selcols="ra,dec,mjd,scan_id,frame_num"),timeout=180)
                r.raise_for_status()
                assert "mjd" in r.text.lower() and "scan_id" in r.text.lower()
                path.write_bytes(r.content)
            a=Table.read(path,format="ascii.ipac").to_pandas()
            break
        except (AssertionError,ValueError,requests.RequestException):
            if attempt==2:
                raise
            time.sleep(2**attempt)
    body=b"\n".join(sorted(l.strip() for l in path.read_bytes().splitlines() if l.strip() and not l.startswith(b"\\")))
    d=a.sort_values("dist").drop_duplicates(["scan_id","frame_num"]).sort_values("mjd")
    p=d[d.dist<=2.0]
    return dict(key=row.key,ra=ra,dec=dec,rows=len(a),frames=len(d),within_two_arcsec=len(p),
                epochs=int((d.mjd.diff()>30).sum())+int(len(d)>0),
                near_epochs=int((p.mjd.diff()>30).sum())+int(len(p)>0),
                first=d.mjd.min(),last=d.mjd.max(),sha256=sha256(body).hexdigest())


def main():
    t=pd.read_csv(HERE/"sample.csv")
    selected=t[t.clock_screen|(t.detectors>0)]
    with ThreadPoolExecutor(3) as pool:
        out=pd.DataFrame(pool.map(inspect,selected.itertuples()))
    save(out,"wise_windows")
    print(out.drop(columns="sha256").to_string(index=False))


if __name__=="__main__":
    main()
