"""Separate ACS exposure check with independent pairs and a fresh stellar transform."""

import io
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from obtain import C, dec, part, ra
from register import tie, warp

SPLIT = {
    "03": ["j8r802" + u + "q" for u in ("d1", "d2", "ee", "eg")],
    "13": ["jbxr02" + u + "q" for u in ("nm", "no", "nr", "nt")],
    "25": ["jfjn02" + u + "q" for u in ("sl", "sm", "so")],
}


def hd(n, at):
    f = io.BytesIO(part(n, at, 46080))
    k = fits.Header.fromfile(f)
    return k, at + f.tell()


def strip(n):
    n += "_flc"
    h, at = hd(n, 0)
    for i in range(2):
        k, pos = hd(n, at)
        nx, ny = k["NAXIS1"], k["NAXIS2"]
        assert (nx, ny) == (4096, 2048) and k["EXTNAME"] == "SCI" and k["BITPIX"] == -32
        for z in list(k):
            if z.startswith(("D2IM", "CPDIS", "DP1", "DP2")):
                del k[z]
        w = WCS(k)
        b = pos + (nx * ny * 4 + 2879) // 2880 * 2880
        _err, z = hd(n, b)
        dq, z = hd(n, z + (nx * ny * 4 + 2879) // 2880 * 2880)
        assert dq["EXTNAME"] == "DQ" and dq["BITPIX"] == 16
        at = z + (nx * ny * 2 + 2879) // 2880 * 2880
        x, y = np.rint(w.all_world2pix([[ra, dec]], 0)[0]).astype(int)
        x0 = max(0, x - 840)
        x1 = min(nx, x + 840)
        y0 = max(0, y - 840)
        y1 = min(ny, y + 840)
        if y1 - y0 < 12:
            continue

        def load(start, t, nx=nx, x0=x0, x1=x1, y0=y0, y1=y1):
            nb = np.dtype(t).itemsize * nx
            return np.vstack(
                [
                    np.frombuffer(
                        part(n, start + nb * l, nb * min(390, y1 - l)), dtype=t
                    ).reshape(-1, nx)[:, x0:x1]
                    for l in range(y0, y1, 390)
                ]
            )

        a = load(pos, ">f4").astype(float)
        bad = load(z, ">i2") != 0
        a[bad] = np.nan
        w = w[y0:y1, x0:x1]
        yield a / h["EXPTIME"], w


def run(tag):
    for n in SPLIT[tag]:
        p = C / (n + "-single.npy")
        if p.exists():
            continue
        rows = list(strip(n))
        print(n, len(rows), flush=True)
        make(n, rows)


def make(n, rows):
    from scipy import ndimage as nd

    U = np.load(C / "stars.npy")
    imgs = []
    for a, w in rows:
        near = nd.distance_transform_edt(
            np.isnan(a), return_distances=False, return_indices=True
        )
        # Fill only for scene registration and subpixel interpolation. Mask detector defects again.
        clean = a[tuple(near)]
        t, meta = tie(U, warp(clean, w), 0.45)
        assert meta[:, -1].sum() >= 20
        out = warp(clean, w, t)
        bad = warp(np.isnan(a).astype(float), w, t)
        out[bad > 0.25] = np.nan
        imgs.append(out - np.nanmedian(out))
    s = np.sum(np.isfinite(imgs), axis=0)
    z = np.nansum(imgs, axis=0) / np.where(s > 0, s, np.nan)
    np.save(C / (n + "-single.npy"), z)


if __name__ == "__main__":
    for k in sys.argv[1:]:
        run(k)


def pairs(tag):
    f = [np.load(C / (n + "-single.npy")) for n in SPLIT[tag]]
    import warnings

    def avg(stack):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return np.nanmedian(np.stack(stack), axis=0)

    return [avg(f[::2]), avg(f[1::2]), avg(f)]
