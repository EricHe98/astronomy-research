"""Fetch only the named SPOC products. The three 120 s samples are disjoint."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib, io, time, re
import numpy as np

CACHE = Path(__file__).resolve().parents[2] / "data" / "cache" / "eruption"
S3 = "https://stpubdata.s3.amazonaws.com/"
CONTROLS = [14, 15, 3, 6]
DEVEL = [
    16,
    17,
    18,
    20,
    21,
    23,
    24,
    26,
    40,
    41,
    47,
    48,
    50,
    51,
    *range(53, 60),
    10,
    11,
    12,
    13,
    27,
    30,
    33,
    37,
    38,
    39,
]
LATE = [*range(73, 79), *range(81, 87), 87, 90, 93, 94, 97]
FAST = [40, 41, 47, 48, 50, 51, *range(53, 60), *range(73, 79), 81, 82, 83]
Z = [
    63,
    64,
    65,
    66,
    67,
    88,
    3,
    6,
    10,
    11,
    12,
    13,
    27,
    30,
    33,
    37,
    38,
    39,
    87,
    90,
    93,
    94,
    97,
]
GROUPS = dict(control=CONTROLS, development=DEVEL, later=LATE, fast=FAST)


def source(s):
    if s in Z:
        return (
            514563738 if 27 <= s <= 39 else 272551828,
            121.86563239647,
            -76.53351806371,
        )
    return 219107776, 271.059369029, 67.903409384


def prefix(s):
    t = f"{source(s)[0]:016d}"
    return (
        f"tess/public/tid/s{s:04d}/"
        + "/".join(t[i : i + 4] for i in range(0, 16, 4))
        + "/"
    )


def fetch(s, fast=False):
    import requests
    from astropy.io import fits

    CACHE.mkdir(exist_ok=True, parents=True)
    tic, ra, dec = source(s)
    key = prefix(s)
    suf = "a_fast-lc.fits" if fast else "s_lc.fits"
    spec = f"-s{s:04d}-{tic:016d}-"
    found = list(CACHE.glob("tess*" + spec + "*-" + suf))
    if found:
        (p,) = found
    else:
        for attempt in range(4):
            try:
                r = requests.get(S3, params={"list-type": 2, "prefix": key}, timeout=40)
                r.raise_for_status()
                (name,) = [
                    i.split("/")[-1]
                    for i in re.findall("<Key>([^<]+)</Key>", r.text)
                    if spec in i and i.endswith("-" + suf)
                ]
                p = CACHE / name
                u = (
                    S3 + key + name
                    if attempt % 2 == 0
                    else "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
                    + name
                )
                r = requests.get(u, timeout=100)
                r.raise_for_status()
                with fits.open(io.BytesIO(r.content)) as h:
                    assert h[0].header["TICID"] == tic and h[1].data["TIME"].size > 5000
                p.write_bytes(r.content)
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(2 + attempt)
    with fits.open(p) as h:
        v = h[0].header
        a = h[1].header
        assert v["TICID"] == tic and v["SECTOR"] == s
        off = 3600 * np.hypot(
            (ra - v["RA_OBJ"]) * np.cos(np.deg2rad(dec)), dec - v["DEC_OBJ"]
        )
        assert off < 10 and a["BJDREFI"] == 2457000 and a["TIMESYS"] == "TDB"
        assert abs(a["TIMEDEL"] * 86400 - (20 if fast else 120)) < 0.01
        x = h[1].data
        t, y, dy, z, q = [
            x[k].astype(float)
            for k in ["TIME", "SAP_FLUX", "SAP_FLUX_ERR", "PDCSAP_FLUX", "QUALITY"]
        ]
        ok = (q == 0) & np.isfinite(t + y + dy) & (dy > 0)
        assert np.all(np.diff(t[ok]) > 0)
        d = dict(
            file=p.name,
            sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
            sector=s,
            sec=20 if fast else 120,
            offset_as=round(off, 3),
            camera=v["CAMERA"],
            ccd=v["CCD"],
            crowd=a["CROWDSAP"],
            captured=a["FLFRCSAP"],
            total=len(x),
            used=int(sum(ok)),
        )
        return t[ok], y[ok], z[ok], d


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=GROUPS)
    group = parser.parse_args().group

    def task(s):
        t, y, z, d = fetch(s, group == "fast")
        print(
            s,
            d["used"],
            t[0],
            t[-1],
            d["crowd"],
            d["offset_as"],
            np.percentile(y, [5, 20, 95, 99]),
            flush=True,
        )

    list(ThreadPoolExecutor(4).map(task, GROUPS[group]))
