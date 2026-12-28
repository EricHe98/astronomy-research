"""Byte-checked MAST ranges for the mosaics, context planes and detector frames."""

import concurrent.futures as cf
import hashlib
import io
import sys
import time
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

C = Path("../../data/cache/hh211")
VISITS = ("01257-o003_t005", "04531-o001_t001")
FILTERS = {"212": "clear-f212n", "470": "f444w-f470n"}


def name(band, j):
    return f"jw{VISITS[j]}_nircam_{FILTERS[band]}_i2d.fits"


def headers(raw):
    f = io.BytesIO(raw)
    main = fits.Header.fromfile(f)
    sci = fits.Header.fromfile(f)
    assert sci["EXTNAME"] == "SCI" and sci["BITPIX"] == -32 and sci["BUNIT"] == "MJy/sr"
    return main, sci, f.tell()


def part(arg):
    import requests

    fn, j, end = arg
    url = "https://mast.stsci.edu/api/v0.1/Download/file"
    path = C / f"{fn}.{j}"
    if path.exists() and path.stat().st_size == end - j:
        return path.read_bytes()
    for n in range(5):
        try:
            with requests.get(
                url,
                params={"uri": "mast:JWST/product/" + fn},
                headers={"Range": f"bytes={j}-{end - 1}"},
                timeout=(15, 90),
                stream=True,
            ) as r:
                r.raise_for_status()
                if r.status_code != 206 or not r.headers["Content-Range"].startswith(
                    f"bytes {j}-{end - 1}/"
                ):
                    raise OSError(
                        "wrong byte range " + str(r.headers.get("Content-Range"))
                    )
                b = r.content
                if len(b) != end - j:
                    raise OSError("incomplete mosaic range")
                path.write_bytes(b)
                return b
        except (requests.RequestException, OSError) as e:
            print(fn, j, str(e)[:160], flush=True)
            if n == 4:
                raise
            time.sleep(1 + n * 3)


def get(band, j):
    fn = name(band, j)
    C.mkdir(exist_ok=True, parents=True)
    size = 144000
    b = part((fn, 0, size))
    main, h, k = headers(b)
    stop = k + 4 * h["NAXIS1"] * h["NAXIS2"]
    chunk = 4096000
    jobs = [(fn, i, min(stop, i + chunk)) for i in range(size, stop, chunk)]
    with cf.ThreadPoolExecutor(4) as pool:
        raw = b"".join([b, *pool.map(part, jobs)])
    digest = hashlib.sha256(raw[k:]).hexdigest()
    print(fn, h["MJD-AVG"], main["CAL_VER"], main["CRDS_CTX"], digest, flush=True)
    im = np.frombuffer(raw, dtype=">f4", offset=k).reshape(h["NAXIS2"], h["NAXIS1"])
    return im, WCS(h, fix=False), h["MJD-AVG"], digest


if __name__ == "__main__":
    for b in sys.argv[1:]:
        for i in range(2):
            get(b, i)
