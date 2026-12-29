"""Download only the requested set of public PDS 70 Hubble visits."""

import functools
import operator
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

C = Path("../../data/cache")
GROUPS = {
    "early": [f"ie2v{j:02d}010" for j in range(1, 19)],
    "reference": [f"if74{j:02d}010" for j in range(1, 13)],
    "feb": [f"if74{j:02d}010" for j in range(13, 21)],
    "march": ["ifh4a1010"],
}


def get(name):
    path = C / name
    if not path.exists():
        for attempt in range(5):
            try:
                r = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": "mast:HST/product/" + name},
                    timeout=(18, 70),
                )
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0
                part = path.with_suffix(".part")
                part.write_bytes(r.content)
                with fits.open(part) as h:
                    assert h[0].header["FILENAME"].lower() == name
                    assert (
                        h[-1].fileinfo()["datLoc"] + h[-1].fileinfo()["datSpan"]
                        == part.stat().st_size
                    )
                part.replace(path)
                break
            except (requests.RequestException, AssertionError, KeyError, OSError) as e:
                if attempt == 4:
                    raise
                print("retry", name, str(e)[:80], flush=True)
                time.sleep(2**attempt)
    return path


def members(v):
    tab = fits.getdata(get(v + "_asn.fits"), 1)
    files = [
        row["MEMNAME"].lower() + "_flc.fits"
        for row in tab
        if row["MEMTYPE"].startswith("EXP")
    ]
    assert len(files) > 0 and len(files) == len(set(files))
    return files


def download(groups):
    C.mkdir(parents=True, exist_ok=True)
    visits = functools.reduce(operator.iadd, (GROUPS[g] for g in groups), [])
    with ThreadPoolExecutor(5) as pool:
        sets = list(pool.map(members, visits))
        files = functools.reduce(operator.iadd, sets, [])
        assert len(files) == len(set(files))
        print(len(files), [len(a) for a in sets], flush=True)
        for j, _ in enumerate(pool.map(get, files), 1):
            if j % 30 == 0:
                print("received", j, flush=True)


if __name__ == "__main__":
    import sys

    download(sys.argv[1:])
