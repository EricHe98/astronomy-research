"""Byte-range SPHEREx reader for public uncompressed science and tiled integer flags."""

import hashlib
import io
import sys
import time
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

from archive import C, inventory, names, parallel, sample, session

warnings.filterwarnings("ignore", category=FITSFixedWarning)
calibrations = {}


def ranged(url, off, length):
    with session().get(
        url, headers={"Range": f"bytes={off}-{off + length - 1}"}, timeout=(10, 40), stream=True
    ) as r:
        r.raise_for_status()
        if r.status_code != 206 or not r.headers["Content-Range"].startswith(
            f"bytes {off}-{off + length - 1}/"
        ):
            raise ValueError("range unsupported")
        buf = r.content
        assert len(buf) == length
        return buf


def block(a):
    return a + b"\0" * (-len(a) % 2880)


def image(url, xy):
    buf = ranged(url, 0, 40320)
    header = fits.Header.fromstring(buf[2880:])
    assert header["EXTNAME"] == "IMAGE" and header["NAXIS1"] == header["NAXIS2"] == 2040
    start = 2880 + len(header.tostring())
    wc = WCS(header, naxis=2)
    x, y = wc.all_world2pix([xy], 0)[0]
    x0, y0 = np.clip(np.rint([x - 15.5, y - 15.5]).astype(int), 0, 2008)
    flag = start + header.data_size_padded
    fb = ranged(url, flag, 46080)
    fh = fits.Header.fromstring(fb)
    assert (fh["ZCMPTYPE"], fh["ZTILE1"], fh["ZTILE2"], fh["NAXIS1"], fh["ZNAXIS1"]) == (
        "RICE_1",
        2040,
        1,
        8,
        2040,
    )
    fh_len = len(fh.tostring())
    var = flag + fh_len + fh.data_size_padded
    ptr = np.frombuffer(fb, dtype=">i4", offset=fh_len, count=4080).reshape(-1, 2)[y0 : y0 + 32].copy()
    a = ptr[0, 1].item()
    count = ptr[:, 0].sum().item()
    assert np.all(np.diff(ptr[:, 1]) == ptr[:-1, 0]) and "THEAP" not in fh
    heap = ranged(url, flag + fh_len + 8 * 2040 + a, count)
    ptr[:, 1] -= a
    fh["ZNAXIS2"] = fh["NAXIS2"] = 32
    fh["PCOUNT"] = count
    for k in ["CHECKSUM", "DATASUM", "ZHECKSUM", "ZDATASUM"]:
        fh.pop(k, None)
    packed = buf[:2880] + fh.tostring().encode("ascii") + block(ptr.tobytes() + heap)
    with fits.open(io.BytesIO(packed), memmap=False) as h:
        flags = h[1].data[:, x0 : x0 + 32].copy()
    vh = fits.Header.fromstring(ranged(url, var, 20160))
    assert vh["EXTNAME"] == "VARIANCE" and vh.data_size_padded == header.data_size_padded

    def plane(loc, h):
        assert h["BITPIX"] == -32 and "BZERO" not in h and "BSCALE" not in h
        b = ranged(url, loc + y0 * 2040 * 4, 32 * 2040 * 4)
        return np.frombuffer(b, dtype=">f4").reshape(32, 2040)[:, x0 : x0 + 32].copy()

    img = plane(start, header)
    variance = plane(var + len(vh.tostring()), vh)
    key = (
        header["DETECTOR"],
        tuple(
            sorted(
                {
                    str(s)
                    for s in header["HISTORY"]
                    if str(s).startswith(("[CALIB] epsf ", "[CALIB] spectral_wcs "))
                }
            )
        ),
    )
    assert len(key[1]) == 2
    if key not in calibrations:
        zodi = var + len(vh.tostring()) + vh.data_size_padded
        z = fits.Header.fromstring(ranged(url, zodi, 20160))
        assert z["EXTNAME"] == "ZODI"
        eps = zodi + len(z.tostring()) + z.data_size_padded
        eh = fits.Header.fromstring(ranged(url, eps, 11520))
        assert eh["EXTNAME"] == "EPSF"
        end = eps + len(eh.tostring()) + eh.data_size_padded
        wh = fits.Header.fromstring(ranged(url, end, 5760))
        assert wh["EXTNAME"] == "WCS-WAVE"
        cal = ranged(url, eps, end - eps + len(wh.tostring()) + wh.data_size_padded)
        digest = hashlib.sha256(cal).hexdigest()
        file = C / (digest + ".cal")
        if not file.exists():
            tmp = C / (digest + url.split("/")[-1] + ".tmp")
            tmp.write_bytes(cal)
            tmp.replace(file)
        calibrations[key] = digest
    for k in list(header):
        if k.startswith("CRPIX1"):
            header[k] -= int(x0)
        if k.startswith("CRPIX2"):
            header[k] -= int(y0)
    for k in ["DATASUM", "CHECKSUM"]:
        header.pop(k, None)
    out = io.BytesIO()
    fits.HDUList(
        [
            fits.PrimaryHDU(),
            fits.ImageHDU(img, header, name="IMAGE"),
            fits.ImageHDU(flags, name="FLAGS"),
            fits.ImageHDU(variance, name="VARIANCE"),
        ]
    ).writeto(out)
    return out.getvalue() + calibrations[key].encode("ascii")


def fetch(arg):
    n, u = arg
    p = C / n / "spx" / u.split("/")[-1]
    if p.exists() or p.with_suffix(".cut").exists():
        return
    p.parent.mkdir(parents=True, exist_ok=True)
    key = u.split("/ibe/data/spherex/")[1]
    xy = sample.loc[n, ["ra", "dec"]].values.astype(float)
    for i in range(4):
        try:
            data = image("https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/" + key, xy)
            tmp = p.with_suffix(".partial")
            tmp.write_bytes(data)
            tmp.replace(p.with_suffix(".cut"))
            return
        except (AssertionError, KeyError, ValueError):
            raise
        except Exception:
            if i == 3:
                raise
            time.sleep(2**i)


def comparison():
    """Compare one cutout per detector per release with independent IBE delivery."""
    from archive import get, pos

    n = "J2100+2122"
    urls = inventory(n)
    for release in ("dr1", "qr3"):
        for j in range(1, 7):
            u = next(q for q in urls if "/" + release + "/" in q and f"D{j}_spx" in q)
            q = get(C / "audit" / u.split("/")[-1], u, {"center": pos(n), "size": 0.055})
            z = image(
                "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/"
                + u.split("/ibe/data/spherex/")[1],
                sample.loc[n, ["ra", "dec"]].values.astype(float),
            )
            c = (C / (z[-64:].decode() + ".cal")).read_bytes()
            with fits.open(q, memmap=False) as a, fits.open(io.BytesIO(z[:-64] + c)) as b:
                assert a[1].header["MJD-AVG"] == b[1].header["MJD-AVG"]
                # IBE clips the requested box at a chip edge. The cloud reader
                # shifts the box inward. Compare identical detector coordinates.
                origins = np.array(
                    [[1 - h[1].header[k] for k in ("CRPIX2A", "CRPIX1A")] for h in [a, b]], int
                )
                lo = origins.max(axis=0)
                hi = (origins + np.array([h[1].data.shape for h in [a, b]])).min(axis=0)
                assert np.all(hi - lo >= 14)

                def common(h, start, k, lo=lo, hi=hi):
                    y, x = lo - start
                    v, w = hi - start
                    return h[k].data[y:v, x:w].tobytes()

                for ext in ["IMAGE", "FLAGS", "VARIANCE"]:
                    assert common(a, origins[0], ext) == common(b, origins[1], ext), (q, ext)
                for ext in ["EPSF", "WCS-WAVE"]:
                    assert a[ext].data.tobytes() == b[ext].data.tobytes(), (q, ext)
                print("Matched", release, j, q.name, flush=True)


if __name__ == "__main__":
    if "--compare" in sys.argv:
        comparison()
    else:
        t = time.time()
        for n in sys.argv[1:] or names:
            rows = inventory(n)
            print(n, len(rows), round(time.time() - t), flush=True)
            if parallel(fetch, [(n, u) for u in rows], 10):
                raise RuntimeError("Cutouts missing. Run again to resume.")
