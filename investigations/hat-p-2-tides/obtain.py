"""MAST SPOC two-minute photometry. Fetch the control set separately before HAT-P-2."""

import hashlib
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

C = Path("../../data/cache")
STAR = 39903405
BENCH = 63328020
REF = [39947162, 40050870, 334796372, 219519952, 57160378, 115277273]
SECTORS = [24, 25, 51, 52, 78, 79]
GROUPS = {
    "benchmark": {BENCH: [15, 16]},
    "reference": {k: SECTORS for k in REF},
    "first": {STAR: SECTORS[:2]},
    "later": {STAR: SECTORS[2:]},
}


def get(name, url, params, magic):
    import requests

    C.mkdir(parents=True, exist_ok=True)
    path = C / name
    if path.exists():
        return path
    for trial in range(5):
        try:
            resp = requests.get(url, params=params, timeout=(15, 60))
            resp.raise_for_status()
            raw = resp.content
            if not raw.lstrip().startswith(magic):
                raise ValueError(raw[:80])
            if magic == b"{":
                assert len(resp.json()["data"]) > 0
            else:
                from astropy.io import fits

                assert len(raw) % 2880 == 0
                with fits.open(io.BytesIO(raw)) as h:
                    assert "PDCSAP_FLUX" in h[1].columns.names and len(h[1].data) > 500
            path.write_bytes(raw)
            return path
        except (OSError, ValueError, AssertionError, KeyError) as err:
            print(name, trial, str(err)[:120], flush=True)
            if trial == 4:
                raise
            time.sleep(3 + trial * 3)


def products(tic):
    q = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "pagesize": 2000,
        "page": 1,
        "params": {
            "columns": "obsid,obs_id,obs_collection,target_name,t_min,t_max,t_exptime,dataproduct_type,provenance_name",
            "filters": [
                {"paramName": "target_name", "values": [str(tic)]},
                {"paramName": "obs_collection", "values": ["TESS"]},
            ],
        },
    }
    p = get(
        str(tic) + ".json",
        "https://mast.stsci.edu/api/v0/invoke",
        {"request": json.dumps(q)},
        b"{",
    )
    return [
        a["obs_id"]
        for a in json.loads(p.read_bytes())["data"]
        if a["provenance_name"] == "SPOC" and a["t_exptime"] == 120
    ]


def curve(tic, s, names):
    from astropy.io import fits

    (name,) = [k for k in names if f"-s{s:04d}-{tic:016d}-" in k and k.endswith("-s")]
    name += "_lc.fits"
    f = get(
        name,
        "https://mast.stsci.edu/api/v0.1/Download/file/",
        {"uri": "mast:TESS/product/" + name},
        b"SIMPLE",
    )
    with fits.open(f, memmap=False) as h:
        a = h[1].data
        hdr = h[1].header
        star = h[0].header
        assert star["TICID"] == tic and star["SECTOR"] == s
        assert (
            hdr["TIMESYS"] == "TDB"
            and hdr["BJDREFI"] == 2457000
            and abs(hdr["TIMEDEL"] * 86400 - 120) < 0.01
        )
        use = (
            (a["QUALITY"] == 0)
            & np.isfinite(a["TIME"])
            & np.isfinite(a["PDCSAP_FLUX"])
            & (a["PDCSAP_FLUX"] > 0)
        )
        t = a["TIME"][use]
        assert len(t) > 500 and np.all(np.diff(t) > 0)
        out = {
            "meta": np.array(
                [
                    tic,
                    s,
                    star["CAMERA"],
                    star["CCD"],
                    len(a),
                    len(t),
                    hdr["CROWDSAP"],
                    hdr["FLFRCSAP"],
                ]
            ),
            "name": np.array(name),
            "sha": np.array(hashlib.sha256(f.read_bytes()).hexdigest()),
            "time": np.rint((t - 1000) * 8640000).astype("int64"),
        }
        for k in ["PDCSAP", "SAP"] if tic == STAR else ["PDCSAP"]:
            y = a[k + "_FLUX"][use].astype(float)
            out[k] = (1e6 * (y / np.nanmedian(y) - 1)).astype("float32")
        print(tic, s, len(t), flush=True)
        return out


def fetch(key):
    sample = GROUPS[key]
    with ThreadPoolExecutor(4) as pool:
        streams = dict(zip(sample, pool.map(products, sample), strict=True))
        jobs = {
            (tic, s): pool.submit(curve, tic, s, streams[tic])
            for tic in sample
            for s in sample[tic]
        }
        return {
            f"{tic}_{s}_{k}": v
            for (tic, s), job in jobs.items()
            for k, v in job.result().items()
        }


def read(data, tic, sectors, kind="PDCSAP"):
    series = {}
    for s in sectors:
        code = f"{tic}_{s}_"
        meta = data[code + "meta"]
        assert tuple(meta[:2]) == (tic, s)
        series[s] = (
            1000 + data[code + "time"] / 8640000.0,
            data[code + kind].astype(float),
        )
        assert len(series[s][0]) == meta[5]
    return series


def hubble_products():
    """Read a small subset of the Jacobs et al. ZIP64 archive, by byte range.
    Offsets refer to the single release 10996753. No archive code is executed.
    """
    import struct
    import zipfile
    import zlib

    import requests

    url = "https://zenodo.org/api/records/10996753/files/RDM_HAT-P-2b_WFC3.zip/content"
    length = 7622416228
    start = 7621164789
    C.mkdir(parents=True, exist_ok=True)

    def piece(a, b):
        p = C / f"range{a}-{b}"
        if not p.exists():
            for trial in range(4):
                try:
                    with requests.get(
                        url,
                        headers={
                            "Range": f"bytes={a}-{b - 1}",
                            "Accept-Encoding": "identity",
                        },
                        timeout=120,
                        stream=True,
                    ) as r:
                        r.raise_for_status()
                        if (
                            r.status_code != 206
                            or r.headers.get("Content-Range", "")
                            != f"bytes {a}-{b - 1}/{length}"
                        ):
                            raise ValueError(
                                "Zenodo did not honor the range. Stopping before the full download."
                            )
                        buf = r.content
                        if len(buf) != b - a:
                            raise OSError("short read")
                        p.write_bytes(buf)
                        break
                except OSError:
                    if trial == 3:
                        raise
                    time.sleep(4)
        return p.read_bytes()

    class Reader(io.RawIOBase):
        def __init__(self):
            super().__init__()
            self.pos = 0
            self.tail = piece(start, length)

        def seekable(self):
            return True

        def seek(self, offset, whence=0):
            self.pos = [0, self.pos, length][whence] + offset
            return self.pos

        def tell(self):
            return self.pos

        def read(self, n=-1):
            a = self.pos
            self.pos = min(a + n, length) if n >= 0 else length
            assert a >= start
            return self.tail[a - start : self.pos - start]

    with zipfile.ZipFile(Reader()) as z:
        files = z.infolist()
    assert len(files) == 6792

    def segment(lo, hi):
        a = files[lo].header_offset
        blob = piece(a, files[hi].header_offset)

        def member(i):
            info = files[i]
            j = info.header_offset - a
            assert (
                blob[j : j + 4] == b"PK\x03\x04"
                and info.compress_type == 8
                and info.file_size < 1000000
            )
            pos = j + 30 + sum(struct.unpack_from("<HH", blob, j + 26))
            txt = zlib.decompress(blob[pos : pos + info.compress_size], -15)
            assert zlib.crc32(txt) == info.CRC and len(txt) == info.file_size
            return txt

        return member, hashlib.sha256(blob).hexdigest()

    spectrum, digest = segment(1151, 1702)
    check, check_sha = segment(1707, 1708)
    assert files[1707].filename.endswith("/full_LC_stel_puls_orb_params.txt")
    checktimes = np.loadtxt(io.BytesIO(check(1707)))[0]
    rows = []
    for j in range(1151, 1702):
        name = files[j].filename
        if name.startswith("RDM_HAT-P-2b_WFC3/Data/hstscan-output/") and name.endswith(
            "q_spec.txt"
        ):
            r = spectrum(j)
            stamp = float(r.splitlines()[1].split()[1])
            rows.append(
                (
                    stamp,
                    name.split("/")[-1].split("_")[0],
                    np.loadtxt(io.BytesIO(r), skiprows=2),
                )
            )
    rows.sort(key=lambda r: r[0])
    dates, names, flux = zip(*rows, strict=True)
    x = np.stack(flux)
    assert x.shape == (276, 200, 3) and len(set(names)) == 276
    wave = x[0, :, 0]
    assert np.max(np.ptp(x[:, :, 0], axis=0)) == 0
    good = (wave > 1.12) & (wave < 1.655)
    assert good.sum() == 115
    assert np.array_equal(np.delete(np.array(dates), [*range(12), 252]), checktimes)

    def summed(take):
        return x[:, take, 1].sum(1)

    return {
        "time": np.array(dates) - 2457000,
        "id": np.array(names),
        "blue+red": summed(good),
        "blue": summed(good & (wave < 1.39)),
        "red": summed(good & (wave >= 1.39)),
        "sha": np.array([digest, check_sha]),
    }


def extract():
    data = {}
    for group in GROUPS:
        data.update(fetch(group))
    data.update({"hst_" + k: v for k, v in hubble_products().items()})
    return data


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="Create a new packet, refusing to overwrite a reference",
    )
    target = Path("photometry.npz")
    if parser.parse_args().write:
        if target.exists():
            parser.error(f"{target} already exists. Omit --write to compare.")
        data = extract()
        with target.open("xb") as out:
            np.savez_compressed(out, **data)
        print("Packet SHA-256", hashlib.sha256(target.read_bytes()).hexdigest())
    else:
        with np.load(target, allow_pickle=False) as ref:
            fresh = extract()
            assert set(ref) == set(fresh)
            for k, arr in fresh.items():
                if k.endswith("_sha") and not np.array_equal(arr, ref[k]):
                    print("Source bytes differ", k, arr)
                elif arr.dtype.kind == "f":
                    np.testing.assert_allclose(
                        arr, ref[k], rtol=0, atol=1e-5 if k.endswith("SAP") else 1e-10
                    )
                else:
                    np.testing.assert_array_equal(arr, ref[k])
        print("All timestamps, fluxes and identities agree.")
