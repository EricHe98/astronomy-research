"""Fetch Hubble WFC3/UVIS charge-transfer-corrected images by archive visit."""

import csv
import hashlib
import io
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

C = Path("../../data/cache")
MAST = "https://mast.stsci.edu/api/v0.1/Download/file/"
ESA = "https://hst.esac.esa.int/tap-server/tap/sync"
VISITS = {
    "early": ["icxa01", "idnt54", "idnt55"],
    "may": ["if6w01"],
    "july": ["if6w02"],
}


def roster():
    p = C / "roster77.csv"
    if not p.exists():
        q = "SELECT TOP 12000 observation_id,proposal_id,instrument_configuration,obs_type,pi_name,target_name,exposure_duration,start_time_mjd,release_date FROM ehst.observation WHERE proposal_id IN ('14192','14475','14798','15360','17540')"
        r = requests.get(
            ESA,
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
            timeout=90,
        )
        r.raise_for_status()
        assert len(list(csv.DictReader(io.StringIO(r.text)))) >= 242
        p.write_bytes(r.content)
    return sorted(
        csv.DictReader(p.read_text(encoding="utf-8-sig").splitlines()),
        key=lambda a: float(a["start_time_mjd"]),
    )


def region(name, start, end):
    for i in range(5):
        try:
            with requests.get(
                MAST,
                params={"uri": "mast:HST/product/" + name},
                headers={"Range": f"bytes={start}-{end - 1}"},
                timeout=(15, 60),
                stream=True,
            ) as r:
                r.raise_for_status()
                assert r.status_code == 206 and r.headers["Content-Range"].startswith(
                    f"bytes {start}-"
                )
                b = r.content
                assert len(b) == end - start
                return b
        except (requests.RequestException, AssertionError, OSError) as exc:
            if i == 4:
                raise
            print(name, start, str(exc)[:65], flush=True)
            time.sleep(2**i)


def header(b):
    stream = io.BytesIO(b)
    h = fits.Header.fromfile(stream)
    return h, stream.tell()


def length(h):
    n = h["NAXIS1"] * h["NAXIS2"] * (abs(h["BITPIX"]) // 8)
    return ((n + 2879) // 2880) * 2880


def crop(row):
    # Early observations are full 168 MB double-chip files. Read only UVIS2
    # science and DQ rows around the commanded position via HTTP byte ranges.
    import numpy as np

    root = row["observation_id"]
    path = C / (root + ".npz")
    if path.exists():
        return root, path.stat().st_size
    name = root + "_flc.fits"
    b = region(name, 0, 72000)
    h, n = header(b)
    s, m = header(b[n:])
    assert h["ROOTNAME"].lower() == root and h["FILTER"] == "F350LP"
    assert s["EXTNAME"] == "SCI" and s["BITPIX"] == -32 and s["CCDCHIP"] == 2
    start = n + m
    nx, ny = s["NAXIS1"], s["NAXIS2"]
    if nx > 1200:
        assert h["APERTURE"] == "UVIS2-C1K1C-CTE"
        x, y, w = 203, 203, 616
    else:
        x = y = 0
        w = max(nx, ny)

    def pixels(start, dtype):
        rowlen = nx * np.dtype(dtype).itemsize
        data = region(name, start + y * rowlen, start + min(y + w, ny) * rowlen)
        return np.frombuffer(data, dtype=dtype).reshape(-1, nx)[
            :, x : x + w
        ].copy(), hashlib.sha256(data).hexdigest()

    a, sha = pixels(start, ">f4")
    i = start + length(s)
    err, l = header(region(name, i, i + 20160))
    assert err["EXTNAME"] == "ERR"
    j = i + l + length(err)
    dq, l = header(region(name, j, j + 20160))
    assert dq["EXTNAME"] == "DQ" and dq["BITPIX"] == 16 and dq["NAXIS1"] == nx
    q, dsha = pixels(j + l, ">i2")
    assert dq.get("BZERO", 0) == 0
    tmp = path.with_suffix(".part")
    with tmp.open("wb") as out:
        np.savez_compressed(
            out, a=a, q=q, x=x, y=y, h=h.tostring(), s=s.tostring(), sha=sha, dsha=dsha
        )
    tmp.replace(path)
    return root, path.stat().st_size


def download(groups):
    C.mkdir(parents=True, exist_ok=True)
    visits = [v for key in groups for v in VISITS[key]]
    rows = [r for r in roster() if r["observation_id"][:6] in visits]
    assert len(rows) == sum({"early": 44, "may": 28, "july": 14}[k] for k in groups)
    with ThreadPoolExecutor(5) as pool:
        for n, (root, size) in enumerate(pool.map(crop, rows)):
            print(n + 1, root, size, flush=True)


if __name__ == "__main__":
    download(sys.argv[1:])
