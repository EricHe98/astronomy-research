"""Obtain public level-2 event lists and orbit tables, separated by forecast date."""

import argparse
import hashlib
import io
import json
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests
from astropy.io.votable import parse_single_table
from astropy.time import Time


def catalog(path):
    r = requests.get(
        "https://nasa-heasarc.s3.amazonaws.com/",
        params={"list-type": 2, "prefix": path},
        timeout=28,
    )
    r.raise_for_status()
    return {
        a.findtext("{*}Key"): int(a.findtext("{*}Size"))
        for a in ET.fromstring(r.content).findall("{*}Contents")
    }


C = Path("../../data/cache")


def roster(tab):
    f = C / f"{tab}-121.5959.csv"
    if not f.exists():
        q = f"SELECT TOP 1200 * FROM {tab} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',121.5959,15.4588,0.12))"
        r = requests.get(
            "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync",
            params={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "votable",
                "QUERY": q,
            },
            timeout=60,
        )
        r.raise_for_status()
        x = parse_single_table(io.BytesIO(r.content)).to_table().to_pandas()
        x.columns = x.columns.str.lower()
        x.to_csv(f, index=False)
    x = pd.read_csv(f).sort_values("time")
    x = x[x.time < 61399]
    assert len(x) == {"nicermastr": 34, "chanmaster": 13, "xmmmaster": 5}[tab]
    return x


def download(key, n):
    f = C / Path(key).name
    if not f.exists() or f.stat().st_size != n:
        for base in [
            "https://nasa-heasarc.s3.amazonaws.com/",
            "https://heasarc.gsfc.nasa.gov/FTP/",
            "https://nasa-heasarc.s3.amazonaws.com/",
        ]:
            try:
                with requests.get(base + key, stream=True, timeout=(16, 110)) as r:
                    r.raise_for_status()
                    part = f.with_suffix(".part")
                    with part.open("wb") as o:
                        for b in r.iter_content(1024 * 1024):
                            o.write(b)
                    assert part.stat().st_size == n
                    part.replace(f)
                    break
            except (requests.RequestException, AssertionError) as e:
                print(key, str(e)[:125], flush=True)
                time.sleep(2)
        else:
            raise OSError(key)
    with f.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def one(r):
    obs = int(r.datalinkid)
    nic = obs > 100000
    sub = Time(r.time, format="mjd").isot[:7].replace("-", "_")
    prefix = (
        f"nicer/data/obs/{sub}/{obs}/"
        if nic
        else f"chandra/data/byobsid/{obs % 10}/{obs}/"
    )
    dest = C / f"{obs}.json"
    if dest.exists() and all(
        (C / Path(k).name).exists() for k in json.loads(dest.read_text())
    ):
        return
    for attempt in range(4):
        try:
            items = catalog(prefix)
            files = [
                k
                for k in items
                if (
                    k.endswith(("_0mpu7_cl.evt.gz", ".orb.gz"))
                    if nic
                    else ("/primary/" in k and ("_evt2." in k or "/orbitf" in k))
                )
            ]
            assert len(files) >= 2, (obs, files)
            break
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2)
    d = {k: download(k, items[k]) for k in files}
    dest.write_text(json.dumps(d, indent=1))
    print(obs, "OK", round(sum(items[k] for k in d) / 1e6, 2), flush=True)


def rows(late):
    x = pd.concat([roster(t) for t in ("nicermastr", "chanmaster")])
    return x[(x.time >= 59200) == late]


def xmm(r):
    obs = r.datalinkid
    prefix = f"xmm/data/rev0/{obs}/"
    rev = int(r.xmm_revolution)
    files = catalog(prefix + f"PPS/P{obs}PN")
    files.update(catalog(prefix + f"ODF/{rev:04d}_{obs}_SC"))
    chosen = {
        k: v for k, v in files.items() if k.endswith(("PIEVLI0000.FTZ", "ROS.ASC.gz"))
    }
    assert len(chosen) == 2, chosen
    data = {k: download(k, n) for k, n in sorted(chosen.items())}
    (C / f"{obs}.json").write_text(json.dumps(data, indent=1))
    print(obs, flush=True)


def pn_rows():
    path = C / "xmmmaster-121.5959.csv"
    if not path.exists():
        roster("xmmmaster")
    x = pd.read_csv(path, dtype={"datalinkid": str})
    assert len(x) == 5
    return x.sort_values("time")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--late", action="store_true")
    ap.add_argument("--xmm", action="store_true")
    args = ap.parse_args()
    C.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(4) as pool:
        if args.xmm:
            list(pool.map(xmm, pn_rows().itertuples()))
        else:
            data = rows(args.late)
            list(pool.map(one, data[data.exposure > 0].itertuples()))
