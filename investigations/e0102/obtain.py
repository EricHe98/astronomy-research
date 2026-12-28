"""Public HST inputs. Name epochs explicitly to keep the last one separate."""

import hashlib
import io
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

C = Path("../../data/cache")
INF = {"03": "j8r802010", "13": "jbxr02010", "25": "jfjn02010", "cont": "j8r802020"}


def part(name, i, n):
    p = C / (name + f".{i}.{n}")
    if p.exists() and p.stat().st_size == n:
        return p.read_bytes()
    r = name.split("_")[0]
    for j in range(5):
        try:
            a = requests.get(
                f"https://stpubdata.s3.amazonaws.com/hst/public/{r[:4]}/{r}/{name}.fits",
                headers={"Range": f"bytes={i}-{i + n - 1}"},
                timeout=(8, 35),
            )
            assert (
                a.status_code == 206
                and len(a.content) == n
                and a.headers["Content-Range"].startswith(f"bytes {i}-{i + n - 1}/")
            ), (a.status_code, len(a.content))
            p.write_bytes(a.content)
            return a.content
        except (requests.RequestException, AssertionError, KeyError) as e:
            print(name, str(e)[:100], flush=True)
            time.sleep(1 + j)
    raise RuntimeError(name)


def start(name):
    a = io.BytesIO(part(name, 0, 86400))
    h = fits.Header.fromfile(a)
    k = fits.Header.fromfile(a)
    return h, k, a.tell()


ra = 16 + 2.48 / 240
dec = -72 - 113.92 / 3600

AUX = {"14a": "icbq02010_drc", "14b": "icbq02020_drc"}


def raw(label):
    name = INF[label] + "_drc" if label in INF else AUX[label]
    hp, h, off = start(name)
    w = WCS(h)
    nx, ny = w.pixel_shape
    x, y = np.rint(w.all_world2pix([[ra, dec]], 0)[0]).astype(int)
    half = round(36 / (3600 * np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))))
    x0 = max(0, x - half)
    x1 = min(nx, x + half)
    y0 = max(0, y - half)
    y1 = min(ny, y + half)

    def box(offset):
        z = []
        for j in range(y0, y1, 384):
            n = min(384, y1 - j)
            buf = part(name, offset + 4 * nx * j, n * 4 * nx)
            z.append(np.frombuffer(buf, dtype=">f4").reshape(n, nx)[:, x0:x1])
        return np.vstack(z).astype(">f4")

    data = box(off)
    at = off + 2880 * ((4 * nx * ny + 2879) // 2880)
    b = io.BytesIO(part(name, at, 28800))
    wt = fits.Header.fromfile(b)
    assert (
        wt["EXTNAME"] == "WHT"
        and wt["BITPIX"] == -32
        and wt["NAXIS1"] == nx
        and wt["NAXIS2"] == ny
    )
    weight = box(at + b.tell())
    sha = hashlib.sha256(
        h.tostring().encode() + data.tobytes() + weight.tobytes()
    ).hexdigest()
    data = data.astype(float)
    data[weight <= 0] = np.nan
    assert w.sip is None
    w.wcs.crpix -= [x0, y0]
    return (
        data,
        w,
        {
            "tag": label,
            "product": name,
            "mjd": hp["EXPSTART"],
            "exp": hp["EXPTIME"],
            "x0": x0,
            "y0": y0,
            "sha": sha,
        },
    )


if __name__ == "__main__":
    C.mkdir(parents=True, exist_ok=True)

    def get(k):
        a, _w, _m = raw(k)
        print(
            k,
            a.shape,
            round(np.isfinite(a).mean(), 3),
            np.nanpercentile(a, [1, 50, 95, 99]).round(4),
            flush=True,
        )

    with ThreadPoolExecutor(4) as t:
        list(t.map(get, sys.argv[1:]))
