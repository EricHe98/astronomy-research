"""Rebuild TOI-1338 sector series from MAST. Initial acquisition excludes validation data."""

import hashlib
import io
import json
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

C = Path("../../data/cache/toi")
C.mkdir(exist_ok=True, parents=True)
TIC = 260128333
COORD = (92.1330955, -59.5409853)
SECTORS = tuple([*range(1, 14), *range(27, 40), *range(61, 70)])
NEW = (87, 88, 89, 90, 93, 94, 95, 96, 97, 98)


def fetch(name, url, params=None):
    path = C / name
    if not path.exists():
        for j in range(4):
            try:
                r = requests.get(url, params=params, timeout=(20, 120))
                r.raise_for_status()
                if r.content.startswith(b"<") or len(r.content) < 100:
                    raise ValueError(r.content[:75])
                path.write_bytes(r.content)
                break
            except (ValueError, requests.RequestException):
                if j == 3:
                    raise
                time.sleep(2 ** (j + 1))
    return path


def manifest():
    req = dict(
        service="Mast.Caom.Filtered",
        params=dict(
            columns="obsid,obs_collection,provenance_name,sequence_number,t_exptime,t_min,t_max,target_name,obs_id",
            filters=[
                dict(paramName="target_name", values=[str(TIC)]),
                dict(paramName="obs_collection", values=["TESS"]),
            ],
        ),
        format="json",
        pagesize=500,
        page=1,
    )
    p = fetch(
        "source" + str(TIC), "https://mast.stsci.edu/api/v0/invoke", {"request": json.dumps(req)}
    )
    a = json.loads(p.read_bytes())
    assert a["status"] == "COMPLETE"
    return {
        r["sequence_number"]: r["obs_id"]
        for r in a["data"]
        if r["t_exptime"] == 120 and r["provenance_name"] == "SPOC" and r["t_max"] - r["t_min"] < 35
    }


def file(s, meta):
    if s not in meta:
        return fetch(
            f"ffi{s}.zip",
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
            dict(ra=COORD[0], dec=COORD[1], sector=s, x=13, y=13, units="px"),
        )
    return fetch(
        f"s{s}.fits",
        "https://mast.stsci.edu/api/v0.1/Download/file/",
        dict(uri="mast:TESS/product/" + meta[s] + "_lc.fits"),
    )


def earlier():
    meta = manifest()

    def get(s):
        p = file(s, meta)
        print(s, p.stat().st_size, flush=True)

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(get, SECTORS))


def stamp(a):
    h = hashlib.sha256()
    for row in a:
        x = np.array(row, dtype="<f8", copy=True)
        x[np.isnan(x)] = np.nan
        h.update(str(x.shape).encode())
        h.update(x.tobytes())
    return h.hexdigest()


def fficube(s):
    p = fetch(
        f"ffi{s}.zip",
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        dict(ra=COORD[0], dec=COORD[1], sector=s, x=13, y=13, units="px"),
    )
    with zipfile.ZipFile(p) as z:
        name = next(k for k in z.namelist() if k.endswith("fits"))
        with fits.open(io.BytesIO(z.read(name))) as h:
            assert h[0].header["SECTOR"] == s
            a = h[1].data
            t, q, f = [a[k].astype(float) for k in ("TIME", "QUALITY", "FLUX")]
            x, y = map(float, WCS(h[2].header).world_to_pixel_values(*COORD))
            first = np.array([h[1].header["1CRV4P"], h[1].header["2CRV4P"]])
            return t, q, f, x, y, first


def audit():
    meta = manifest()
    print("sector observations, BTJD bounds, cadence (s), product, detector position if FFI")
    for s in SECTORS:
        if s in meta:
            with fits.open(file(s, meta)) as h:
                assert h[0].header["SECTOR"] == s and h[0].header["TICID"] == TIC
                t = h[1].data["TIME"].astype(float)
                info = ["SPOC"]
        else:
            t, q, f, x, y, first = fficube(s)
            cx, cy = np.array([x, y]) + first
            info = [
                "FFI",
                round(cx, 2),
                round(cy, 2),
                round(np.nanmedian(f[:, round(y), round(x)]), 3),
            ]
            if cx < 44 or cx > 2092 or cy > 2048 or cy < 0:
                assert s in (13, 33) and abs(info[-1]) < 1
                info.append("outside imaging columns")
            elif cy > 2045:
                info.append("edge")
        print(
            s,
            len(t),
            round(np.nanmin(t), 3),
            round(np.nanmax(t), 3),
            round(86400 * np.nanmedian(np.diff(t))),
            *info,
        )


if __name__ == "__main__":
    earlier()
    audit()
