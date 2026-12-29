"""Archive inputs grouped by independent epoch. No science needed for replay."""

import hashlib
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from astropy.io import fits

C = Path("../../data/cache")
RA, DEC = 50.522485, -15.387483
# Unique positive-duration observations from the ESA Hubble footprint join.
GROUPS = {
    # Retrospective WFC3 checks from association-level footprint cross-check.
    "2010-F555W": ["ib1f20dnq"],
    "2010-F814W": ["ib1f20dpq"],
    "2013a-F555W": ["ic1375ibq", "ic1375idq"],
    "2013a-F814W": ["ic1375ijq", "ic1375ilq"],
    "2020-F555W": ["ie7447ckq", "ie7447coq"],
    "2020-F814W": ["ie7447cjq", "ie7447cmq"],
    "2013-F555W": ["ibzy01nfq", "ibzy01nhq"],
    "2013-F814W": ["ibzy01ndq", "ibzy01njq"],
    "2014-F555W": ["icb401gkq", "icb401gos", "icb401gtq"],
    "2014-F814W": ["icb401glq", "icb401gqq", "icb401gvq"],
    "2005-F555W": [
        "j9cb01d3q",
        "j9cb01d4q",
        "j9cb01d6q",
        "j9cb01d8q",
        "j9cb02s6q",
        "j9cb02s7q",
        "j9cb02s9q",
        "j9cb02sbq",
        "j9cb03c7q",
        "j9cb03c8q",
        "j9cb03caq",
        "j9cb03ccq",
        "j9cb04nzq",
        "j9cb04o0q",
        "j9cb04o2q",
        "j9cb04o4q",
        "j9cb05urq",
        "j9cb05usq",
        "j9cb05uuq",
        "j9cb05uwq",
        "j9cb06y8q",
        "j9cb06y9q",
        "j9cb06ybq",
        "j9cb06ydq",
        "j9cb07beq",
        "j9cb07bfq",
        "j9cb07bhq",
        "j9cb07bjq",
        "j9cb08iwq",
        "j9cb08ixq",
        "j9cb08izq",
        "j9cb08j1q",
        "j9cb09uzq",
        "j9cb09v0q",
        "j9cb09v2q",
        "j9cb09v4q",
        "j9cb10ouq",
        "j9cb10ovq",
        "j9cb10oxq",
        "j9cb10ozq",
        "j9cb11f5q",
        "j9cb11f6q",
        "j9cb11f8q",
        "j9cb11faq",
        "j9cb12ecq",
        "j9cb12edq",
        "j9cb12efq",
        "j9cb12ehq",
    ],
    "2005-F814W": [
        "j9cb01daq",
        "j9cb01dcq",
        "j9cb01deq",
        "j9cb01dgq",
        "j9cb03ceq",
        "j9cb03cgq",
        "j9cb03ciq",
        "j9cb03ckq",
        "j9cb07blq",
        "j9cb07bnq",
        "j9cb07bpq",
        "j9cb07brq",
        "j9cb10p1q",
        "j9cb10p3q",
        "j9cb10p5q",
        "j9cb10p7q",
        "j9cb12ejq",
        "j9cb12elq",
        "j9cb12enq",
        "j9cb12epq",
    ],
    "2005-F435W": [
        "j9ee01thq",
        "j9ee01tiq",
        "j9ee01tkq",
        "j9ee01tmq",
        "j9ee02dcq",
        "j9ee02ddq",
        "j9ee02dfq",
        "j9ee02dhq",
    ],
    "2006-F555W": [
        "j9r783ugq",
        "j9r783uhq",
        "j9r783ujq",
        "j9r783ulq",
        "j9r78brbq",
        "j9r78jhdq",
        "j9r78jheq",
        "j9r78jhgq",
        "j9r78jhiq",
    ],
    "2016-F435W": [
        "jcmu01ivq",
        "jcmu01iwq",
        "jcmu02xcq",
        "jcmu02xdq",
        "jcmu03d7q",
        "jcmu03d9q",
        "jcmu04muq",
        "jcmu04mvq",
    ],
    "2016-F555W": [
        "jcmu01j8q",
        "jcmu01jaq",
        "jcmu02xjq",
        "jcmu02xlq",
        "jcmu03dvq",
        "jcmu03dxq",
        "jcmu04n1q",
        "jcmu04n3q",
        "jcmu05c1q",
        "jcmu05c3q",
    ],
    "2016-F814W": [
        "jcmu01j4q",
        "jcmu01j6q",
        "jcmu02xfq",
        "jcmu02xhq",
        "jcmu03dqq",
        "jcmu03dtq",
        "jcmu04mxq",
        "jcmu04mzq",
        "jcmu05c5q",
        "jcmu05c7q",
    ],
    "2019-F435W": [
        "jdjx01ijq",
        "jdjx01ikq",
        "jdjx02r0q",
        "jdjx02r2q",
        "jdjx03rfq",
        "jdjx03rgq",
        "jdjx04hfq",
        "jdjx04hgq",
    ],
    "2019-F555W": [
        "jdjx01iqq",
        "jdjx01isq",
        "jdjx02r8q",
        "jdjx02raq",
        "jdjx03rmq",
        "jdjx03roq",
        "jdjx04hmq",
        "jdjx04hoq",
    ],
    "2018-F555W": ["jdjx55glq", "jdjx55gmq"],
    "2019-F814W": [
        "jdjx01imq",
        "jdjx01ioq",
        "jdjx02r4q",
        "jdjx02r6q",
        "jdjx03riq",
        "jdjx03rkq",
        "jdjx04hiq",
        "jdjx04hkq",
    ],
    "2018-F814W": ["jdjx05apq", "jdjx05arq"],
    "2025-F435W": [
        "jfjg01k7q",
        "jfjg01k8q",
        "jfjg02kjq",
        "jfjg02kkq",
        "jfjg03o0q",
        "jfjg03o1q",
        "jfjg04h8q",
        "jfjg04h9q",
    ],
    "2025-F555W": [
        "jfjg01keq",
        "jfjg01kgq",
        "jfjg02kqq",
        "jfjg02ksq",
        "jfjg03o7q",
        "jfjg03o9q",
        "jfjg04hfq",
        "jfjg04hhq",
        "jfjg05ssq",
        "jfjg05stq",
    ],
    "2025-F814W": [
        "jfjg01kaq",
        "jfjg01kcq",
        "jfjg02kmq",
        "jfjg02koq",
        "jfjg03o3q",
        "jfjg03o5q",
        "jfjg04hbq",
        "jfjg04hdq",
        "jfjg05svq",
        "jfjg05sxq",
    ],
}


import json
import threading

import numpy as np
from astropy.wcs import WCS

local = threading.local()


def chunk(root, start, size):
    import requests

    name = root + "_flc.fits"
    cached = C / name
    if cached.exists():
        with cached.open("rb") as fp:
            fp.seek(start)
            return fp.read(size)
    if not hasattr(local, "s"):
        local.s = requests.Session()
    for attempt in range(5):
        try:
            url = f"https://stpubdata.s3.amazonaws.com/hst/public/{root[:4]}/{root}/{name}"
            kw = {}
            if attempt >= 3:
                url = "https://mast.stsci.edu/api/v0.1/Download/file/"
                kw = {"params": {"uri": "mast:HST/product/" + name}}
            r = local.s.get(
                url,
                headers={"Range": f"bytes={start}-{start + size - 1}"},
                timeout=(15, 60),
                **kw,
            )
            assert r.status_code == 206 and r.headers["Content-Range"].startswith(
                f"bytes {start}-"
            )
            assert len(r.content) == size
            return r.content
        except (requests.RequestException, AssertionError):
            if attempt == 4:
                raise
            time.sleep(attempt + 1)


def sip(h):
    cards = [
        c
        for c in h.cards
        if not c.keyword.startswith(("D2IM", "DP1", "DP2", "CPDIS", "CPERR", "DET2IM"))
    ]
    return WCS(fits.Header(cards))


def plane_size(h):
    return ((h["NAXIS1"] * h["NAXIS2"] * abs(h["BITPIX"]) // 8 + 2879) // 2880) * 2880


def second(root, h1, offset):
    # Bracket the second chip by the sizes of the first three data arrays.
    start = (
        offset
        + plane_size(h1) * 2
        + 2880 * ((2 * h1["NAXIS1"] * h1["NAXIS2"] + 2879) // 2880)
    )
    q = chunk(root, start, 86400)
    for i in range(0, len(q), 2880):
        if q[i : i + 8] == b"XTENSION":
            h = fits.Header.fromstring(q[i:])
            if h["EXTNAME"] == "SCI" and h["EXTVER"] == 2:
                return h, start + i + len(h.tostring())
    raise ValueError(root)


def fetch(pair):
    block, root = pair
    out = C / (root + "-box.npz")
    if out.exists():
        return out
    raw = chunk(root, 0, 86400)
    a = fits.Header.fromstring(raw)
    assert a["ROOTNAME"].lower() == root and a["EXPTIME"] > 0
    assert block.split("-")[-1] in [a.get(k) for k in ["FILTER", "FILTER1", "FILTER2"]]
    h1 = fits.Header.fromstring(raw[len(a.tostring()) :])
    offset = len(a.tostring()) + len(h1.tostring())
    px, py = sip(h1).all_world2pix(RA, DEC, 0)
    planes = [(h1, offset)]
    if py > h1["NAXIS2"] - 10 or py < 0:
        planes.append(second(root, h1, offset))
    choices = []
    for h, offset in planes:
        px, py = sip(h).all_world2pix(RA, DEC, 0)
        ny, nx = h["NAXIS2"], h["NAXIS1"]
        choices.append(
            (
                min(float(py), ny - float(py)),
                h,
                offset,
                round(float(px)),
                round(float(py)),
            )
        )
    edge, h, offset, cx, cy = max(choices, key=lambda r: r[0])
    assert h["BITPIX"] == -32 and h["EXTNAME"] == "SCI"
    # Record even chip-gap visits. Never move the target to a peak.
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    y0 = max(0, cy - 211)
    y1 = min(cy + 212, ny)
    x0 = max(0, cx - 300)
    x1 = min(cx + 301, nx)
    assert y0 < y1 and x0 < x1
    dq0 = offset + 2 * plane_size(h)

    def hdr(i):
        z = chunk(root, i, 17280)
        assert z.startswith(b"XTENSION")
        return fits.Header.fromstring(z)

    eh = hdr(offset + plane_size(h))
    assert eh["EXTNAME"] == "ERR" and plane_size(eh) == plane_size(h)
    dh = hdr(dq0 + len(eh.tostring()))
    assert dh["EXTNAME"] == "DQ" and dh["BITPIX"] == 16 and not dh.get("BZERO")
    dq0 += len(eh.tostring()) + len(dh.tostring())

    def box(start, dtype):
        nb = np.dtype(dtype).itemsize * nx
        raw = chunk(root, start + nb * y0, nb * (y1 - y0))
        return np.frombuffer(raw, dtype=dtype).reshape(y1 - y0, nx)[:, x0:x1].copy()

    sci, dq = box(offset, ">f4"), box(dq0, ">i2")
    digest = hashlib.sha256(
        h.tostring().encode() + sci.tobytes() + dq.tobytes()
    ).hexdigest()
    info = {
        "f": root,
        "band": block,
        "x0": x0,
        "y0": y0,
        "mjd": a["EXPSTART"],
        "exp": a["EXPTIME"],
        "edge": edge,
        "photflam": h["PHOTFLAM"],
        "chip": h["CCDCHIP"],
        "sha": digest,
    }
    tmp = out.with_suffix(".part")
    with tmp.open("wb") as fp:
        np.savez_compressed(
            fp, sci=sci, dq=dq, info=json.dumps(info), header=h.tostring()
        )
    tmp.replace(out)
    return out


def download(stage):
    import requests

    C.mkdir(parents=True, exist_ok=True)
    task = [
        (k, r)
        for k in GROUPS
        if k.split("-")[0] in stage or k in stage
        for r in GROUPS[k]
    ]
    assert task
    failed = []
    with ThreadPoolExecutor(5) as ex:
        fs = {ex.submit(fetch, p): p for p in task}
        for i, f in enumerate(as_completed(fs), 1):
            try:
                p = f.result()
            except (
                OSError,
                ValueError,
                AssertionError,
                requests.RequestException,
                KeyError,
            ) as e:
                print(fs[f], type(e).__name__, str(e)[:100], flush=True)
                failed.append(fs[f])
                continue
            if i % 10 == 0:
                print(i, len(task), p.name, flush=True)
    if failed:
        raise RuntimeError(failed)


def library(block):
    import requests

    yr, filt = block.split("-")
    if yr in ("2010", "2013a", "2013", "2014", "2020"):
        key = f"STDPSFs/WFC3UV/STDPSF_WFC3UV_{filt}"
    else:
        sm = 3 if int(yr) < 2009 else 4
        key = f"STDPBFs/ACSWFC/STDPBF_ACSWFC_{filt}_SM{sm}"
    path = C / (key.split("/")[-1] + ".fits")
    if not path.exists():
        u = "https://www.stsci.edu/~jayander/HST1PASS/LIB/PSFs/" + key + ".fits"
        r = requests.get(u, timeout=60)
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE")
        path.write_bytes(r.content)
    return path


if __name__ == "__main__":
    download(sys.argv[1:])
