"""Rebuild the small, registered science cutouts from the public MAST products."""

import concurrent.futures as cf
import io
import re

import numpy as np
from scipy.ndimage import map_coordinates

from broad import extract, neighbors, intermediate, local_time
from native import build, ids
from obtain import WCS, C, fits, get, headers, name, part
from register import AXIS, CROSS, DEG, DX, POS, SKY, export


def contributor(band, j):
    fn = name(band, j)
    raw = (C / (fn + ".0")).read_bytes()
    _, h, k = headers(raw)
    nx = h["NAXIS1"]
    ny = h["NAXIS2"]
    loc = WCS(h, fix=False).all_world2pix(POS, 0)
    for _ in range(2):
        p = k + 2880 * ((nx * ny * 4 + 2879) // 2880)
        f = io.BytesIO(part((fn, p, p + 14400)))
        h = fits.Header.fromfile(f)
        k = p + f.tell()
    assert h.get("EXTNAME") == "CON" and h["NAXIS3"] == 1 and h["BITPIX"] == 32
    b = DX[band]
    r = int(np.ceil(1.9 / b))

    def getstamp(xy):
        x, y = np.rint(xy).astype(int)
        start = k + 4 * nx * (y - r)
        stop = k + 4 * nx * (y + r + 1)
        data = part((fn, start, stop))
        return (
            np.frombuffer(data, dtype=">u4")
            .reshape(-1, nx)[:, x - r : x + r + 1]
            .copy()
        )

    with cf.ThreadPoolExecutor(4) as ex:
        z = np.stack(list(ex.map(getstamp, loc)))
    # Product sizes for the recorded processing. Recheck associations on a new release.
    size = {
        ("212", 0): 1442050560,
        ("212", 1): 1441157760,
        ("470", 0): 343851840,
        ("470", 1): 343912320,
    }[band, j]
    tail = part((fn, size - 900000, size))
    names = list(
        dict.fromkeys(
            x.decode()
            for x in re.findall(rb"jw[0-9]+_[0-9]+_[0-9]+_nrc[a-z0-9]+_cal.fits", tail)
        )
    )
    assert len(names) == (32 if band == "212" else 8)
    coverage = np.array(
        [np.mean((z[7:9] >> k) & 1, axis=(1, 2)) for k in range(len(names))]
    )
    assert [n for n, v in zip(names, coverage) if min(v) >= 0.98] == ids(band, j)
    return coverage


def overview():
    im, w, *_ = get("470", 0)
    # Jet along the horizontal axis. Grid spacing 0.062 arcsec.
    v, u = np.mgrid[-5:9:0.062, -20:36:0.062]
    loc = w.all_world2pix(
        SKY + (u[..., None] * AXIS + v[..., None] * CROSS).reshape(-1, 2) / DEG, 0
    )
    x, y = loc.min(0).astype(int) - 6
    X, Y = loc.max(0).astype(int) + 7
    return map_coordinates(
        im[y:Y, x:X].astype("f"), (loc - [x, y]).T[::-1], order=1
    ).reshape(v.shape)


def package():
    bundle = {}
    for b in ("212", "470"):
        export(b)
        with np.load(C / f"{b}.npz") as data:
            for key in ("images", "ties", "mjd", "hashes"):
                bundle[key + b] = data[key]
        for j in (0, 1):
            bundle[f"coverage{b}_{j}"] = contributor(b, j)
        bundle["early" + b], bundle["late" + b] = build(b)
        bundle[f"clean{b}_0"], bundle[f"clean{b}_1"] = build(b, clean=True)
        bundle["neighbor" + b], bundle["neighbor_dates" + b] = neighbors(b)
    bundle["intermediate"], bundle["intermediate_dates"] = intermediate()
    bundle["local_dates"] = local_time()
    bundle["field"] = overview()
    bundle["broad"], bundle["broad_dates"] = extract()
    return bundle


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--create",
        action="store_true",
        help="create initial bundle, refusing to overwrite",
    )
    args = parser.parse_args()
    bundle = package()
    if args.create:
        with open("stamps.npz", "xb") as f:
            np.savez_compressed(f, **bundle)
    else:
        with np.load("stamps.npz") as prior:
            assert set(bundle) == set(prior.files)
            for k, v in bundle.items():
                if k.startswith("hashes"):
                    np.testing.assert_array_equal(v, prior[k])
                else:
                    np.testing.assert_allclose(
                        v, prior[k], rtol=2e-6, atol=1e-5, equal_nan=True
                    )
        print("Re-extracted all products and verified the cutouts.")
