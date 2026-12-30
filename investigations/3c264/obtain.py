"""Extract small native-scale stamps around the radio core from MAST mosaics."""

from pathlib import Path
import numpy as np
import json, io, time, warnings
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord

CACHE = Path("../../data/cache/3c264")
CORE = SkyCoord("11 45 05.00904503 +19 36 22.7409909", unit=("hourangle", "deg"))


def roster(reserve=False):
    rows = {}

    def mosaic(name, stub, filt, root, suffix="drc"):
        if "pol" in filt:
            suffix = "drz"
        rows[name] = (
            "mast:HST/product/hst_"
            + stub
            + "_"
            + filt
            + "_"
            + root
            + "_"
            + suffix
            + ".fits"
        )

    if not reserve:
        mosaic("14v", "13327_02_acs_wfc", "f606w", "jca202")
        for name, stub, band, root in [
            ("94r", "5476_4e", "f702w", "u27l4e"),
            ("96r", "5927_04", "f791w", "u34q04"),
            ("96v", "5927_04", "f547m", "u34q04"),
            ("02r", "9069_02", "f702w", "u6ei02"),
        ]:
            mosaic(name, stub + "_wfpc2_pc", band, root, "drz")
        for pol in ("0", "60", "120"):
            mosaic(
                "02p" + pol, "9493_03_acs_hrc", "f606w-pol" + pol + "v", "j8da03", "drz"
            )
        for year, stub, root in [
            ("16", "14159_02", "jcw602"),
            ("18", "15191_02", "jdgl02"),
        ]:
            for pol in ("0", "60", "120"):
                mosaic(
                    year + "p" + pol, stub + "_acs_wfc", "f606w-pol" + pol + "v", root
                )
        for year, stub, root in [
            ("15", "14159_01", "icw601"),
            ("18", "15191_01", "idgl01"),
            ("19", "15191_51", "idgl51"),
        ]:
            for ch, b in zip("ubi", ["f225w", "f475w", "f814w"]):
                mosaic(year + ch, stub + "_wfc3_uvis", b, root)
    else:
        for ch, b in zip("ubi", ["f225w", "f475w", "f814w"]):
            mosaic("26" + ch, "17781_02_wfc3_uvis", b, "iffa02")
        mosaic("26v", "17919_05_acs_wfc", "f606w", "jfk205", "drz")
        for pol in ("0", "60", "120"):
            mosaic("26p" + pol, "17781_01_acs_wfc", "f606w-pol" + pol + "v", "jffa01")
        for ch, b in [("r", "f070w"), ("l", "f444w")]:
            rows["25" + ch] = (
                "mast:JWST/product/jw09226-o014_t005_nircam_clear-" + b + "_i2d.fits"
            )
    return rows


def get(uri, start, n):
    import requests

    path = CACHE / (uri.split("/")[-1] + f".{start}-{n}")
    if not path.exists():
        CACHE.mkdir(exist_ok=True, parents=True)
        for j in range(4):
            try:
                r = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": uri},
                    headers={"Range": f"bytes={start}-{start+n-1}"},
                    timeout=70,
                )
                r.raise_for_status()
                assert (
                    r.status_code == 206
                    and r.headers["Content-Range"].startswith(
                        f"bytes {start}-{start+n-1}/"
                    )
                    and len(r.content) == n
                )
                path.write_bytes(r.content)
                break
            except Exception:
                if j == 3:
                    raise
                time.sleep(2 + j * 2)
    assert path.stat().st_size == n
    return path.read_bytes()


def section(uri, width=2.1):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(io.BytesIO(get(uri, 0, 288000))) as h:
            ph = h[0].header
            a = h["SCI"].header
            w = WCS(a)
            x, y = w.all_world2pix([[CORE.ra.deg, CORE.dec.deg]], 0)[0]
            offset = h["SCI"].fileinfo()["datLoc"]
            cols = a["NAXIS1"]
            assert (
                a["BITPIX"] == -32 and 50 < x < cols - 50 and 50 < y < a["NAXIS2"] - 50
            )
            pp = w.pixel_scale_matrix * 3600
            scl = np.sqrt(abs(np.linalg.det(pp)))
            m = int(width / scl) + 1
            i, j = np.rint([x, y]).astype(int)
            assert m <= j < a["NAXIS2"] - m and m <= i < cols - m
            raw = get(uri, offset + (j - m) * 4 * cols, 4 * cols * (2 * m + 1))
            im = np.frombuffer(raw, ">f4").reshape(-1, cols)[:, i - m : i + m + 1]
            keys = "BUNIT PHOTFLAM PHOTPLAM EXPTIME TEXPTIME EXPSTART EXPEND FILTER FILTER1 FILTER2 PUPIL INSTRUME ORIENTAT PA_V3".split()
            head = {k: a.get(k, ph.get(k)) for k in keys}
            return im.astype(float), np.array([x - i + m, y - j + m]), pp, head


def weight(uri):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(io.BytesIO(get(uri, 0, 288000))) as h:
            a = h["SCI"].header
            w = WCS(a)
            x, y = w.all_world2pix([[CORE.ra.deg, CORE.dec.deg]], 0)[0]
            info = h["SCI"].fileinfo()
            start = info["datLoc"] + info["datSpan"]
            wh = fits.Header.fromstring(get(uri, start, 28800), sep="")
            assert wh["EXTNAME"] == "WHT" and wh["BITPIX"] == -32
            i, j = np.rint([x, y]).astype(int)
            n = wh["NAXIS1"]
            m = int(1.2 / np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix * 3600)))) + 1
            buf = get(
                uri, start + len(wh.tostring()) + (j - m) * 4 * n, (2 * m + 1) * n * 4
            )
            return (
                np.frombuffer(buf, ">f4")
                .reshape(-1, n)[:, i - m : i + m + 1]
                .astype(float)
            )


def pack():
    from detector import native, inputs
    from field import control_rows, field_stamps, pictor
    from apertures import fields

    manifest = {}
    arrays = {}
    for k, uri in {**roster(), **roster(True)}.items():
        im, c, m, h = section(uri)
        arrays[k] = im.astype("f")
        manifest[k] = [uri, c.tolist(), m.tolist(), h]
        if k[:2] in ["14", "15", "16", "18", "19", "26"] and k not in [
            "18u",
            "18b",
            "18i",
        ]:
            arrays["w" + k] = weight(uri).astype("f")
    for k, uri in inputs().items():
        im, dq, m, h = native(uri)
        arrays[k] = im.astype("f")
        arrays["dq" + k] = dq.astype("u2")
        manifest[k] = [uri, None, m.tolist(), h]
    for k, a in fields().items():
        arrays["comp" + k] = a
    ps, xy, out, pa, c = control_rows()
    z, offsets, matches, roll = field_stamps()
    manifest["control"] = pictor()
    arrays.update(
        ps=ps,
        xy=xy,
        out=out,
        rolls=pa,
        nfield=c,
        picture=z,
        offsets=offsets,
        matches=matches,
        controlroll=roll,
    )
    arrays["manifest"] = np.frombuffer(json.dumps(manifest).encode(), dtype=np.uint8)
    target = Path(__file__).with_name("jet.npz")
    if not target.exists():
        np.savez_compressed(target, **arrays)
        return
    with np.load(target, allow_pickle=False) as ref:
        assert set(ref.files) == set(arrays)
        for key, val in arrays.items():
            if val.dtype.kind == "f":
                np.testing.assert_allclose(
                    val, ref[key], rtol=1.0e-6, atol=1.0e-7, err_msg=key
                )
            else:
                np.testing.assert_array_equal(val, ref[key], err_msg=key)
    print("Archive replay matches all reference arrays")


if __name__ == "__main__":
    pack()
