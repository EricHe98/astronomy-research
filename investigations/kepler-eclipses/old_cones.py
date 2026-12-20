"""Use Gator for the AllWISE cones outside the initial small TAP batch."""
from astropy.table import Table
from concurrent.futures import ThreadPoolExecutor
import time
import requests
from basics import C,sample
from wise_download import OLD,GATOR

def stage(a):
    dest=C/f"old-{a.KIC}.csv"
    if dest.exists():
        return
    cache=C/f"early-{a.KIC}.tbl"
    pos=f"{a.RA_ICRS:.8f} {a.DE_ICRS:+.8f}"
    params=dict(catalog="allwise_p3as_mep",spatial="Cone",objstr=pos,radius="5",radunits="arcsec",
                outfmt="1",selcols=OLD)
    for i in range(4):
        try:
            if not cache.exists():
                r=requests.get(GATOR,params=params,timeout=(16,180))
                r.raise_for_status()
                if b"w1mpro_ep" not in r.content[:16000]:
                    raise ValueError("Missing AllWISE columns")
                cache.write_bytes(r.content)
            t=Table.read(cache,format="ascii.ipac").to_pandas()
            t[OLD.split(",")].to_csv(dest,index=False,lineterminator="\n")
            return
        except (ValueError,requests.RequestException) as err:
            if i==3:
                raise
            time.sleep(2**i)


if __name__=="__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(stage,sample().iloc[20:].itertuples()))
