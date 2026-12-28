"""Public STIS observing blocks, including failed and withheld visits."""

import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

C = Path("../../data/cache")
URL = "https://mast.stsci.edu/api/v0.1/Download/file/"
SETS = {
    "cs1": [f"obsq{i:02}" for i in range(1, 13)],
    "discovery": [f"oeyw{i:02}" for i in range(7, 25)],
    "november": ["oeyw26"],
    "tentative": ["oeyw33"],
    "test": [f"oeyw{i:02}" for i in range(37, 43)],
}


def ids(visit):
    n = 5 if visit.startswith("oeyw") and int(visit[-2:]) >= 26 else 4
    return [f"{visit}0{j}0" for j in range(1, n + 1)]


def acquire(root):
    path = C / (root + "_sx2.fits")
    if not path.exists():
        for j in range(5):
            try:
                r = requests.get(
                    URL,
                    params={"uri": "mast:HST/product/" + path.name},
                    timeout=(15, 100),
                )
                r.raise_for_status()
                assert r.content[:6] == b"SIMPLE" and len(r.content) % 2880 == 0
                with fits.open(__import__("io").BytesIO(r.content)) as h:
                    assert (
                        h[0].header["ROOTNAME"].lower() == root
                        and h["SCI"].data.shape == (1100, 1100)
                        and h["DQ"].data.shape == (1100, 1100)
                    )
                path.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError, OSError) as exc:
                print(root, str(exc)[:110], flush=True)
                if j == 4:
                    raise
                time.sleep(2**j)
    return path


def fetch(group):
    C.mkdir(parents=True, exist_ok=True)

    def one(v):
        for f in ids(v):
            acquire(f)
        print(v, flush=True)

    with ThreadPoolExecutor(5) as pool:
        list(pool.map(one, SETS[group]))


if __name__ == "__main__":
    import sys

    for g in sys.argv[1:]:
        fetch(g)
