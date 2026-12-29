"""Read selected wavelength ranges of ESO Phase 3 MUSE products."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import io
import time
import warnings

from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
import numpy as np
import requests

C = Path(__file__).resolve().parents[2] / "data" / "cache"
ID = [
    "ADP.2022-01-13T02:25:10.581",
    "ADP.2022-02-07T16:22:25.581",
    "ADP.2021-12-09T19:57:33.807",
]
LINES = (4861.333, 5006.843, 4958.911)


def read(name, start, count):
    f = C / (name.replace(":", "_") + (".head" if start == 0 else f".{start}.{count}"))
    if f.exists() and f.stat().st_size == count:
        return f.read_bytes()
    for i in range(4):
        try:
            r = requests.get(
                "https://dataportal.eso.org/dataPortal/file/" + name,
                headers={"Range": f"bytes={start}-{start+count-1}"},
                timeout=(12, 180),
            )
            r.raise_for_status()
            assert r.status_code == 206 and len(r.content) == count
            assert r.headers["Content-Range"].startswith(
                f"bytes {start}-{start+count-1}/"
            )
            f.write_bytes(r.content)
            return r.content
        except Exception:
            if i == 3:
                raise
            time.sleep(3)


def fetch(k):
    name = ID[k]
    with warnings.catch_warnings(), fits.open(io.BytesIO(read(name, 0, 576000))) as h:
        warnings.simplefilter("ignore")
        hd = h[1].header
        assert h[0].header["SPECSYS"] == "BARYCENT"
        assert hd["CTYPE3"] == "AWAV" and hd["BITPIX"] == -32
        off = h[1].fileinfo()["datLoc"]
        nz, ny, nx = h[1].shape
        w = WCS(hd).celestial
        xy = w.all_world2pix([[136.17294, -32.37986]], 0)[0]
        sc = np.diag(w.pixel_scale_matrix) * [-3600, 3600]
        assert np.max(abs(w.pixel_scale_matrix[[0, 1], [1, 0]])) < 1e-9
        wave = (1 + np.arange(nz) - hd["CRPIX3"]) * hd["CD3_3"] + hd["CRVAL3"]
    arrays, waves, hashes = [], [], []
    for line in LINES:
        a = np.argmin(abs(wave - line)) - 39
        data = read(name, off + a * ny * nx * 4, 80 * ny * nx * 4)
        hashes.append(hashlib.sha256(data).hexdigest())
        arrays.append(np.frombuffer(data, ">f4").reshape(80, ny, nx))
        waves.append(wave[a : a + 80])
    cube = np.array(arrays, dtype=np.float32)
    v = 299792.458 * (np.array(waves) / np.array(LINES)[:, None] - 1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        star = np.nanmedian(cube[:2][abs(v[:2]) > 1650], axis=0)
    yy, xx = np.indices(star.shape)
    # Locate the continuum of the central star independently in each observation.
    sm = gaussian_filter(np.nan_to_num(star), 0.06 / sc[0] if k == 2 else 1)
    sm[np.hypot((xx - xy[0]) * sc[0], (yy - xy[1]) * sc[1]) > 3] = -np.inf
    center = np.unravel_index(np.argmax(sm), sm.shape)[::-1]
    assert np.hypot(*((center - xy) * sc)) < 2.5
    core = np.hypot((xx - center[0]) * sc[0], (yy - center[1]) * sc[1]) < (
        0.22 if k == 2 else 1.5
    )
    weights = np.maximum(np.nan_to_num(star[core]) - np.nanmedian(star), 0)
    ref = np.average(np.c_[xx[core], yy[core]], axis=0, weights=weights)
    assert (
        np.linalg.norm(
            (ref - np.unravel_index(np.nanargmax(star), star.shape)[::-1]) * sc
        )
        < 0.2
    )
    X, Y = (xx - ref[0]) * sc[0], (yy - ref[1]) * sc[1]
    print(
        k,
        name,
        "WCS",
        xy,
        "continuum",
        ref,
        "bounds",
        [q for z in (X, Y) for q in (z.min(), z.max())],
        hashes,
        flush=True,
    )
    np.savez(C / f"spec{k}.npz", cube=cube, v=v, ref=ref, sc=sc, hashes=hashes)


if __name__ == "__main__":
    C.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch, range(3)))
