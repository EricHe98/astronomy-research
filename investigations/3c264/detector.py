"""HST detector-level aperture and quality-flag checks."""

import io, warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from obtain import CORE, roster, get
from scipy.ndimage import median_filter
from measure import local


def inputs():
    items = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k, uri in {**roster(), **roster(True)}.items():
            if k[2] != "p" and k not in (
                "19b",
                "19i",
                "19u",
                "26u",
                "26b",
                "26i",
                "26v",
                "14v",
            ):
                continue
            with fits.open(io.BytesIO(get(uri, 0, 288000))) as f:
                h = f[0].header
                names = sorted(
                    {
                        h[j].split("[")[0]
                        for j in h
                        if j.endswith("DATA") and ".fits[sci," in str(h[j])
                    }
                )
                if k[2] == "p":
                    assert len(names) == 2
                for i, name in enumerate(names):
                    items[k + "_" + str(i)] = "mast:HST/product/" + name
    return items


def native(uri):
    def next_ext(next_header, label):
        sub = fits.Header.fromstring(get(uri, next_header, 28800), sep="")
        assert sub["EXTNAME"] == label and sub["NAXIS"] == 2
        return next_header + len(sub.tostring()), sub

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(io.BytesIO(get(uri, 0, 288000))) as f:
            h = f[0].header
            a = f[1].header.copy()
            start = f[1].fileinfo()["datLoc"]
            first = f[1].fileinfo()["datSpan"]
            assert a["EXTNAME"] == "SCI" and a["BITPIX"] == -32
            if a.get("CCDCHIP") == 2:
                err, eh = next_ext(start + first, "ERR")
                off, dh = next_ext(err + first, "DQ")
                start, a = next_ext(
                    off + ((dh["NAXIS1"] * dh["NAXIS2"] * 2 + 2879) // 2880) * 2880,
                    "SCI",
                )
                assert a["CCDCHIP"] == 1
            for key in list(a):
                if key.startswith(("CPDIS", "D2IM", "DP1", "DP2")):
                    del a[key]
            w = WCS(a, naxis=2)
            i, j = np.rint(w.all_world2pix([[CORE.ra.deg, CORE.dec.deg]], 0)[0]).astype(
                int
            )
            v = w.all_pix2world([[i, j], [i + 1, j], [i, j + 1]], 0)
            mat = ((v[1:] - v[:1]) * np.array([np.cos(CORE.dec.radian), 1]) * 3600).T
            size = int(1.45 / np.sqrt(abs(np.linalg.det(mat)))) + 1
            cols = a["NAXIS1"]
            assert size <= i < cols - size and size <= j < a["NAXIS2"] - size

            def read(data, ty):
                n = np.dtype(ty).itemsize
                return (
                    np.frombuffer(
                        get(
                            uri, data + (j - size) * cols * n, (size * 2 + 1) * cols * n
                        ),
                        ty,
                    )
                    .reshape(-1, cols)[:, i - size : i + size + 1]
                    .astype(float)
                )

            err, eh = next_ext(start + first, "ERR")
            assert eh["BITPIX"] == -32 and eh["NAXIS1"] == cols
            off, dh = next_ext(err + first, "DQ")
            assert dh["BITPIX"] == 16 and dh["NAXIS1"] == cols
            dq = read(off, ">i2").astype(int)
            sci = read(start, ">f4")
            assert a["BUNIT"] == "ELECTRONS"
            header = dict(
                t=h["EXPTIME"],
                roll=h["PA_V3"],
                flag=h["EXPFLAG"],
                mjd=h["EXPSTART"],
                cal=a["PHOTFLAM"] * a["PHOTPLAM"] ** 2 / 2.99792458e18 * 1.0e29,
            )
            return sci, dq, mat, header


def cleaned(raw, mask=~(32 | 64 | 128), wings=False):
    a, dq, mat, h = raw
    reject = (dq & mask) != 0
    z = np.where(reject, median_filter(a, size=3), a).astype(float) / h["t"]
    ref = np.array([len(z) // 2] * 2)
    p, sig = local(z, ref, mat, method="wings" if wings else "primary")
    return z, p, mat, sig
