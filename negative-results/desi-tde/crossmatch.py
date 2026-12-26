"""Known-transient crossmatch through the ALeRCE broker.

A flare in ZTF isn't a discovery if a survey already reported and classified
it. This checks every credible lead against ZTF alerts near its position,
which is also a fast way to find supernovae the spectrum couldn't exclude.
"""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))


def one(r):
    for i in range(8):
        try:
            resp = requests.get(
                "https://api.alerce.online/ztf/v1/objects/",
                params={"ra": r.target_ra, "dec": r.target_dec,
                        "radius": 10, "page_size": 10}, timeout=60)
            items = resp.json().get("items", [])
            break
        except Exception:
            time.sleep(5 * (i + 1))
    else:
        items = []
    out = []
    for it in items:
        out.append({"targetid": int(r.targetid), "oid": it.get("oid"),
                    "ndet": it.get("ndet"), "firstmjd": it.get("firstmjd"),
                    "lastmjd": it.get("lastmjd"), "class": it.get("class"),
                    "probability": it.get("probability"),
                    "meanra": it.get("meanra"), "meandec": it.get("meandec"),
                    "mean_mjd": r.mean_mjd, "z": r.z})
    return out


def main(n=1000):
    v = pd.read_csv(os.path.join(HERE, "vetted.csv"))
    leads = v[v.oiii_snr < 10].head(n)
    with ThreadPoolExecutor(8) as ex:
        results = list(ex.map(one, list(leads.itertuples())))
    rows = [x for r in results for x in r]
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(HERE, "alerce.csv"), index=False)
    print(f"{len(leads)} leads, {len(df)} alert matches, "
          f"{df.targetid.nunique() if len(df) else 0} objects")
    if len(df):
        # Alerts whose span covers the DESI epoch are the relevant ones.
        k = df[(df.firstmjd < df.mean_mjd + 200) & (df.lastmjd > df.mean_mjd - 400)]
        print(k.to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1000)
