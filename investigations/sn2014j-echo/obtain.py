"""Retrieve calibrated HST images covering SN 2014J, grouped by epoch."""

import hashlib
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

C = Path("../../data/cache")
# HST/ESA ObsCore spatial query plus verification against FITS headers.
GROUPS = {
    "before": ["j9l021d8q", "j9l022dgq", "j9l023doq", "j9l024dwq"],
    "216": [
        "ici204" + k + "q"
        for k in [
            "ex",
            "ey",
            "ez",
            "f0",
            "gd",
            "ge",
            "gf",
            "gg",
            "gh",
            "gi",
            "gj",
            "gk",
        ]
    ],
    "365": ["ici205c" + k + "s" for k in "efghijklmnop"],
    "533": ["icu001b" + k + "q" for k in "23456789abce"],
    "699": [
        "icu002" + k + "q"
        for k in [
            "gu",
            "gv",
            "gw",
            "gy",
            "gz",
            "h0",
            "h1",
            "h2",
            "h3",
            "h4",
            "h5",
            "h6",
        ]
    ],
    "881": ["icu003" + k + "q" for k in ["dw", "e1", "e2", "e3"]],
    "988": ["id6h01b" + k + "q" for k in "0234"],
    "1138": ["id6h02n" + k + "q" for k in "67bc"],
    "1296": ["id6h03o" + k + "q" for k in "rstu"],
    "1415": ["idi139m9q", "idi139mdq"],
    "4073": ["jfeo02" + k + "q" for k in ["ao", "ap", "as", "aw"]],
    "4275": ["jfeo52qxq"],
}
CAL = list(GROUPS)[:10]
UV = {
    "uvpre": ["icbo05c8q", "icbo05cbq", "icbo05cfq"],
    "uv": ["if7p01rlq", "if7p01rqq", "if7p01rsq"],
}
RED = {
    "redpre": ["j9l021d5q", "j9l022ddq", "j9l023dlq", "j9l024dtq"],
    "red": ["jdxk29" + k + "q" for k in ["om", "on", "op", "or"]],
}
GROUPS.update(UV)
GROUPS.update(RED)


def digest(p):
    with p.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def fetch(root):
    name = root + "_flc.fits"
    p = C / name
    part = p.with_suffix(".part")
    if not p.exists():
        for attempt in range(5):
            try:
                with requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": "mast:HST/product/" + name},
                    timeout=(15, 90),
                    stream=True,
                ) as r:
                    r.raise_for_status()
                    with part.open("wb") as f:
                        for v in r.iter_content(1024 * 1024):
                            f.write(v)
                with fits.open(part) as h:
                    last = h[-1].fileinfo()
                    assert last["datLoc"] + last["datSpan"] == part.stat().st_size
                    assert h[0].header["FILENAME"].lower() == name
                    band = (
                        "F336W"
                        if root in UV["uvpre"] + UV["uv"]
                        else "F814W"
                        if root in RED["redpre"] + RED["red"]
                        else "F555W"
                    )
                    assert band in [
                        h[0].header.get(k) for k in ("FILTER", "FILTER1", "FILTER2")
                    ]
                    assert h[0].header["EXPTIME"] >= 30
                part.replace(p)
                break
            except (AssertionError, OSError, requests.RequestException) as e:
                if attempt == 4:
                    raise
                print(root, "retry", str(e)[:95], flush=True)
                time.sleep(2**attempt)
    return p


if __name__ == "__main__":
    C.mkdir(exist_ok=True, parents=True)
    groups = CAL if sys.argv[1:] == ["training"] else sys.argv[1:]
    assert groups
    with ThreadPoolExecutor(4) as pool:
        for i, p in enumerate(
            pool.map(fetch, [r for key in groups for r in GROUPS[key]]), 1
        ):
            print(i, p.name, p.stat().st_size, flush=True)
