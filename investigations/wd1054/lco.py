"""Las Cumbres Sinistro. Read only headers and BANZAI source tables."""

import hashlib
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

C = Path("../../data/cache")
API = "https://archive-api.lco.global/frames/"
local = threading.local()


def session():
    if not hasattr(local, "s"):
        local.s = requests.Session()
    return local.s


def page(k):
    p = C / f"lco80-{k}.json"
    if not p.exists() or time.time() - p.stat().st_mtime > 150000:
        q = {
            "RLEVEL": 91,
            "limit": 100,
            "OBJECT": "LP 849-31",
            "start": "2022-12-01",
            "end": "2025-07-01",
            "offset": k,
        }
        r = session().get(API, params=q, timeout=(15, 90))
        r.raise_for_status()
        r.json()
        p.write_bytes(r.content)
    return json.loads(p.read_bytes())["results"]


def listing():
    C.mkdir(exist_ok=True, parents=True)
    allrows = []
    for k in range(0, 20000, 100):
        rows = page(k)
        allrows.extend(rows)
        if len(rows) < 100:
            break
    assert len(allrows) == len({v["id"] for v in allrows})
    assert all(
        v["target_name"] == "LP 849-31" and v["primary_optical_element"] == "ip"
        for v in allrows
    )
    return sorted(allrows, key=lambda v: v["id"])


def part(v, x, n):
    r = session().get(
        v["url"], headers={"Range": f"bytes={x}-{x + n - 1}"}, timeout=(12, 35)
    )
    if r.status_code != 206:
        raise OSError(r.status_code)
    assert r.headers["Content-Range"].startswith(f"bytes {x}-")
    return r.content


def span(h):
    return 2880 * ((h["NAXIS1"] * h["NAXIS2"] + h.get("PCOUNT", 0) + 2879) // 2880)


def getcat(v):
    key = v["id"]
    p = C / "cat80" / f"{key}.fits"
    if p.exists():
        return "cached"
    # Skip the compressed pixel heap using its actual dimensions.
    raw = part(v, 0, 34560)
    assert raw.startswith(b"SIMPLE") and raw[2880:].startswith(b"XTENSION")
    h = fits.Header.fromstring(raw[2880:])
    assert h["EXTNAME"] == "SCI" and h["TIMESYS"] == "UTC"
    head = 2880 + len(h.tostring())
    x = head + span(h)
    q = part(v, x, 141120)
    if not q.startswith(b"XTENSION"):
        raise ValueError("layout")
    cat = fits.Header.fromstring(q)
    if cat["EXTNAME"] != "CAT":
        # Some failed WCS fits have only SCI, BPM and ERR.
        if h["WCSERR"] == 0:
            raise ValueError("missing table on a solved frame")
        end = 0
    else:
        end = len(cat.tostring()) + span(cat)
    if len(q) < end:
        q += part(v, x + len(q), end - len(q))
    assert len(q) >= end
    # Cache actual primary header, relevant science keywords in a separate
    # JSON sidecar and the untouched FITS table, never a signed URL.
    keys = [
        "DATE-OBS",
        "EXPTIME",
        "LONGITUD",
        "LATITUDE",
        "HEIGHT",
        "WCSERR",
        "L1FWHM",
        "AIRMASS",
        "SATURATE",
        "PIXSCALE",
    ]
    d = {k: h.get(k) for k in keys}
    d["sha"] = hashlib.sha256(raw[:head] + q[:end]).hexdigest()
    p.with_suffix(".json").write_text(json.dumps(d))
    p.write_bytes(raw[:2880] + q[:end])
    return "ok"


def fetch(v):
    for delay in (0, 2, 8):
        try:
            if delay:
                time.sleep(delay)
            return getcat(v)
        except (
            OSError,
            requests.RequestException,
            ValueError,
            KeyError,
            AssertionError,
        ) as e:
            why = type(e).__name__
    return why


def run(rows):
    from collections import Counter

    (C / "cat80").mkdir(exist_ok=True)
    count = Counter()
    with ThreadPoolExecutor(5) as pool:
        for j, s in enumerate(pool.map(fetch, rows)):
            count[s] += 1
            if (j + 1) % 500 == 0:
                print(j + 1, count, flush=True)
    print(count, flush=True)


if __name__ == "__main__":
    import sys

    rows = listing()
    print(len(rows), flush=True)
    run(rows[::400] if "--sample" in sys.argv else rows)
