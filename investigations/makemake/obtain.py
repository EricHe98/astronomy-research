"""Public HST archive selection. Separate early and forecast eras by program."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests, json, time
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

CACHE = Path("../../data/cache/makemake")
PUBLIC = ("13668", "15207", "15500", "18006")


def mast(query):
    r = requests.get(
        "https://mast.stsci.edu/api/v0/invoke",
        params={"request": json.dumps(query)},
        timeout=55,
    )
    r.raise_for_status()
    a = r.json()
    assert a["status"] == "COMPLETE"
    return a["data"]


def roster():
    p = CACHE / "roster.json"
    if not p.exists():
        CACHE.mkdir(exist_ok=True, parents=True)
        d = mast(
            {
                "service": "Mast.Caom.Filtered",
                "format": "json",
                "pagesize": 5000,
                "page": 1,
                "params": {
                    "columns": "obsid,obs_id,obs_collection,target_name,t_min,t_max,t_exptime,dataproduct_type,provenance_name,instrument_name,filters,proposal_id,dataRights,t_obs_release",
                    "filters": [
                        {
                            "paramName": "target_name",
                            "values": ["MAKEMAKE", "Makemake"],
                        },
                        {"paramName": "obs_collection", "values": ["HST", "JWST"]},
                    ],
                },
            }
        )
        keep = [
            x
            for x in d
            if x["proposal_id"] in PUBLIC
            and x["dataRights"] == "PUBLIC"
            and x["instrument_name"] == "WFC3/UVIS"
        ]
        assert len(keep) == 260 and len(set(x["obs_id"] for x in keep)) == 260
        p.write_text(json.dumps(sorted(keep, key=lambda x: x["t_min"])))
    return json.loads(p.read_text())


def images(sample):
    return [
        r for r in roster() if (r["proposal_id"] == "18006") == (sample == "reserve")
    ]


def visit(r):
    return r["obs_id"][:6]


def get(r):
    key = r["obs_id"]
    path = CACHE / (key + "_flc.fits")
    if path.exists():
        return path
    for attempt in range(4):
        try:
            url = "https://mast.stsci.edu/api/v0.1/Download/file"
            res = requests.get(
                url, params={"uri": "mast:HST/product/" + path.name}, timeout=65
            )
            res.raise_for_status()
            tmp = path.with_suffix(".part")
            tmp.write_bytes(res.content)
            with fits.open(tmp) as hd:
                assert hd[0].header["ROOTNAME"].lower() == key and hd["SCI"].data.size
            tmp.replace(path)
            return path
        except Exception as e:
            if attempt == 3:
                raise
            time.sleep(1 + attempt * 2)


if __name__ == "__main__":
    import sys

    for part in sys.argv[1:]:
        assert part in ("early", "reserve")
        with ThreadPoolExecutor(5) as pool:
            for j, path in enumerate(pool.map(get, images(part))):
                if j % 12 == 0:
                    print(j, path.name, flush=True)
