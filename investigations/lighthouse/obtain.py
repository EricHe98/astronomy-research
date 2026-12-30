"""Fetch only explicitly selected, public Chandra primary products."""

from pathlib import Path
import hashlib
import re
import sys
from concurrent.futures import ThreadPoolExecutor
import requests
from astropy.io import fits

CACHE = Path("../../data/cache/lighthouse")
SETS = {
    "edge": (2754, 3720),
    "control": (20207, 20208, 22080),
    "old": (12420, 13787, 16007, 16517, 16518, 17422, 17421),
    "discovery": (28520, 28519, 28352, 30570, 30571, 30572, 30573),
    "reserve": (
        30110,
        30106,
        30109,
        28353,
        30878,
        28521,
        28522,
        28517,
        28518,
        30105,
        32004,
        30108,
        32068,
        32069,
        30107,
    ),
}


def fetch(obs):
    folder = CACHE / str(obs)
    folder.mkdir(exist_ok=True, parents=True)
    for base in (
        "https://cxc.cfa.harvard.edu/cdaftp",
        "https://heasarc.gsfc.nasa.gov/FTP/chandra/data",
    ):
        try:
            url = f"{base}/byobsid/{obs%10}/{obs}/primary/"
            for kind in ["evt2"]:
                files = list(folder.glob(f"*_{kind}.fits.gz"))
                if files:
                    assert len(files) == 1
                    continue
                index = requests.get(url, timeout=30)
                index.raise_for_status()
                (name,) = set(
                    re.findall(
                        rf"acisf{obs:05d}[_0-9]*N\d+_{kind}\.fits\.gz", index.text
                    )
                )
                r = requests.get(url + name, timeout=210)
                r.raise_for_status()
                tmp = folder / (name + ".part")
                tmp.write_bytes(r.content)
                with fits.open(tmp) as h:
                    assert int(h[1].header["OBS_ID"]) == obs and len(h[1].data)
                tmp.replace(folder / name)
            print(obs, "ready", flush=True)
            return
        except Exception as e:
            print(obs, e, flush=True)
    raise RuntimeError(obs)


def product(obs, kind):
    (p,) = (CACHE / str(obs)).glob(f"*_{kind}.fits.gz")
    return p


if __name__ == "__main__":
    for key in sys.argv[1:]:
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(fetch, SETS[key]))
