"""Public GO-17139 only. Query all visits for dispositions, download only listed SX2 associations."""

import io
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests

from stis import TRAIN, C


def query(q, n=None):
    r = requests.get(
        "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync",
        params={"QUERY": q, "LANG": "ADQL", "REQUEST": "doQuery", "FORMAT": "csv"},
        timeout=(12, 75),
    )
    if r.status_code != 200:
        print(r.status_code, r.text[-410:])
        return
    if n:
        (C / n).write_bytes(r.content)
    print(r.text[:510], flush=True)


q = """select top 3500 o.observationid,o.prpid,o.prptitle,o.trgname,o.insname,p.productid,p.datarights,p.releasedate,p.dataproducttype,p.timmin,p.enrbandpassname,p.producturi,p.timexposure from dbo.caomobservation o join dbo.caomplane p on p.observationtid=o.observationtid where o.collection='HST' and (o.observationid like 'ofh0%' or o.observationid like 'of9a%' or o.observationid like 'oeyw%')"""

import time
from concurrent.futures import as_completed

from astropy.io import fits


def fetch(u):
    p = C / u.split("/")[-1]
    if p.exists():
        return p
    for i in range(4):
        try:
            r = requests.get(
                "https://mast.stsci.edu/api/v0.1/Download/file/",
                params={"uri": u},
                timeout=(20, 125),
            )
            r.raise_for_status()
            if (
                r.status_code != 200
                or r.content[:6] != b"SIMPLE"
                or len(r.content) % 2880
            ):
                raise ValueError("Not full FITS")
            with fits.open(io.BytesIO(r.content)) as h:
                assert h[0].header["FILENAME"].lower() == p.name and h[
                    "SCI"
                ].data.shape == (1100, 1100)
                assert h["DQ"].data.shape == (1100, 1100)
            p.write_bytes(r.content)
            return p
        except Exception:
            if i == 3:
                raise
            time.sleep(3 * (i + 1))


def grab(ids):
    a = pd.read_csv(C / "fomrights")
    a = a[
        (a.datarights == "PUBLIC")
        & (a.prpid == 17139)
        & a.producturi.str.endswith("_sx2.fits")
    ]
    a = a[a.observationid.str.slice(4, 6).astype(int).isin(ids)].sort_values("timmin")
    print(len(a))
    with ThreadPoolExecutor(5) as pool:
        tasks = {pool.submit(fetch, u): u for u in a.producturi}
        for j, w in enumerate(as_completed(tasks)):
            try:
                p = w.result()
                if j % 6 == 0:
                    print(j, p.name, flush=True)
            except Exception as e:
                raise RuntimeError(tasks[w]) from e


if __name__ == "__main__":
    C.mkdir(parents=True, exist_ok=True)
    if not (C / "fomrights").is_file():
        query(q, "fomrights")
    grab(
        {"train": TRAIN + [33], "first": [37, 39, 41], "repeat": [38, 40, 42]}[
            sys.argv[1]
        ]
    )
