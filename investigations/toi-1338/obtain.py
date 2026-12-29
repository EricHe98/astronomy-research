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
TIC = 260128333
COORD = (92.1330955, -59.5409853)
SECTORS = (*range(1, 14), *range(27, 40), *range(61, 70))
NEW = (87, 88, 89, 90, 93, 94, 95, 96, 97, 98)


def fetch(name, url, params=None):
    C.mkdir(exist_ok=True, parents=True)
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
    req = {
        "service": "Mast.Caom.Filtered",
        "params": {
            "columns": "obsid,obs_collection,provenance_name,sequence_number,t_exptime,t_min,t_max,target_name,obs_id",
            "filters": [
                {"paramName": "target_name", "values": [str(TIC)]},
                {"paramName": "obs_collection", "values": ["TESS"]},
            ],
        },
        "format": "json",
        "pagesize": 500,
        "page": 1,
    }
    p = fetch(
        "source" + str(TIC), "https://mast.stsci.edu/api/v0/invoke", {"request": json.dumps(req)}
    )
    a = json.loads(p.read_bytes())
    assert a["status"] == "COMPLETE"
    return {
        r["sequence_number"]: r["obs_id"]
        for r in a["data"]
        if r["t_exptime"] == 120
        and r["provenance_name"] == "SPOC"
        and r["obs_id"].count("-s0") == 1
        and r["obs_id"].endswith("-s")
    }


def file(s, meta):
    if s not in meta:
        return fetch(
            f"ffi{s}.zip",
            "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
            {"ra": COORD[0], "dec": COORD[1], "sector": s, "x": 13, "y": 13, "units": "px"},
        )
    return fetch(
        f"s{s}.fits",
        "https://mast.stsci.edu/api/v0.1/Download/file/",
        {"uri": "mast:TESS/product/" + meta[s] + "_lc.fits"},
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
        {"ra": COORD[0], "dec": COORD[1], "sector": s, "x": 13, "y": 13, "units": "px"},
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
            t, _q, f, x, y, first = fficube(s)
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


def controls(s):
    """Nearest ten 2-min stars on the same chip, within 1.25 TESS mag."""
    path = fetch(
        f"targets{s}.csv",
        f"https://tess.mit.edu/public/target_lists/2m/all_targets_S{s:03d}_v1.csv",
    )
    a = np.loadtxt(
        path,
        delimiter=",",
        comments="#",
        skiprows=next(
            i for i, l in enumerate(path.read_text().splitlines()) if l.startswith("TIC")
        )
        + 1,
        usecols=range(6),
    )
    i, c, d, m, x, y = a[a[:, 0] == TIC][0]
    dist = np.hypot((a[:, 4] - x) * np.cos(np.deg2rad(y)), a[:, 5] - y)
    k = (a[:, 1] == c) & (a[:, 2] == d) & (abs(a[:, 3] - m) <= 1.25) & (a[:, 0] != i)
    return a[k][np.argsort(dist[k])[:10], 0].astype(int)


def field(s):
    meta = manifest()

    def get(i):
        obs = meta[s].replace(f"{TIC:016d}", f"{i:016d}")
        path = fetch(
            f"s{s}_{i}.fits",
            "https://mast.stsci.edu/api/v0.1/Download/file/",
            {"uri": "mast:TESS/product/" + obs + "_lc.fits"},
        )
        assert fits.getheader(path)["TICID"] == i
        return path

    with ThreadPoolExecutor(4) as ex:
        return list(ex.map(get, controls(s)))


def velocities():
    """Rebuild Standing et al. (2023) Tables 3–5, including the 23 flagged rows."""
    import re

    from pypdf import PdfReader

    p = fetch("2301.10794.pdf", "https://arxiv.org/pdf/2301.10794")
    assert (
        hashlib.sha256(p.read_bytes()).hexdigest()
        == "8048bbee7289fd2c591c0871b5b74cecdccdf1e7089bb63aebc271be9fadf9ec"
    )
    text = "\n".join(page.extract_text() for page in PdfReader(p).pages[-6:])
    result = []
    for row in text.splitlines():
        if "Table 3:" in row:
            instrument = 0
        if "Table 4:" in row:
            instrument = 1
        if "Table 5:" in row:
            instrument = 2
        match = re.fullmatch(r"\s*([A-Z/]*?)\s*(5\d{4}\.\d+)\s+([\d.]+)\s+([\d.]+)\s+.*", row)
        if match:
            flag, t, v, e = match.groups()
            result.append([instrument, float(t) - 57000, float(v) * 1000, float(e) * 1000, flag])
    assert len(result) == 184
    assert [sum((r[0] == 0) == k and not r[-1] for r in result) for k in (True, False)] == [
        58,
        103,
    ]
    return result


if __name__ == "__main__":
    earlier()
    audit()
