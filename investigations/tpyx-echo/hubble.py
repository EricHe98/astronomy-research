"""Read WFC3 visit-level north-up F547M images and narrow-band checks."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import io
import time
import warnings

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

C = Path(__file__).resolve().parents[2] / "data" / "cache"
FLASH = ("01h", "02h", "05h", "07h", "08h", "09h", "10h")
VISITS = ("12", "13", "15", "16", "17", "58", "23", "24", "25", "60", "60n", "09n")
CENTER = (136.17294, -32.37986)


def ranged(name, start, size):
    f = C / (name + (".head" if start == 0 else f".{start}.{size}"))
    if f.exists() and f.stat().st_size == size:
        return f.read_bytes()
    url = "https://mast.stsci.edu/api/v0.1/Download/file/"
    for retry in range(4):
        try:
            r = requests.get(
                url,
                params={"uri": "mast:HST/product/" + name},
                headers={"Range": f"bytes={start}-{start+size-1}"},
                timeout=(12, 90),
            )
            r.raise_for_status()
            assert r.status_code == 206 and len(r.content) == size
            assert r.headers["Content-Range"].startswith(
                f"bytes {start}-{start+size-1}/"
            )
            f.write_bytes(r.content)
            return r.content
        except Exception:
            if retry == 3:
                raise
            time.sleep(2 + retry)


def fetch(key):
    band = "f658n" if key.endswith("n") else "f547m"
    prog, root = ("13400", "ic7p") if key == "09n" else ("12448", "iboj")
    if key.endswith("h"):
        prog, root, band = "12446", "ibog", "f656n"
    v = key[:2]
    name = f"hst_{prog}_{v}_wfc3_uvis_{band}_{root}{v}_drc.fits"
    hdr = ranged(name, 0, 115200)
    with warnings.catch_warnings(), fits.open(io.BytesIO(hdr)) as hd:
        warnings.simplefilter("ignore")
        sky = WCS(hd[1].header)
        assert np.allclose(
            sky.pixel_scale_matrix * 3600, np.diag([-0.03962, 0.03962]), atol=1e-5
        )
        assert hd[1].header["BITPIX"] == -32
        x, y = sky.all_world2pix([CENTER], 0)[0]
        off, nx, ny = hd[1].fileinfo()["datLoc"], hd[1].shape[1], hd[1].shape[0]
        mjd = hd[0].header["EXPSTART"]
        pa = hd[0].header.get("PA_V3", np.nan)
    ix, iy = round(x), round(y)
    n = 250
    assert n < ix < nx - n and n < iy < ny - n
    b = ranged(name, off + 4 * nx * (iy - n), 4 * nx * (2 * n + 1))
    im = (
        np.frombuffer(b, dtype=">f4")
        .reshape(-1, nx)[:, ix - n : ix + n + 1]
        .astype("f4")
    )
    print(key, name, mjd, pa, np.nanmax(im), flush=True)
    np.savez(
        C / f"stamp{key}.npz",
        im=im,
        pos=[n + x - ix, n + y - iy],
        mjd=mjd,
        name=name,
        pa=pa,
        sha256=hashlib.sha256(b).hexdigest(),
    )


if __name__ == "__main__":
    C.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, VISITS + FLASH))
