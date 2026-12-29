"""MAST retrieval. Explicit sector lists keep reserved measurements sealed."""

import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

C = Path("../../data/cache")
TIC = 170203297
SAMPLES = {
    "planet": (333657795, [42, 43]),
    "lens": (382044802, list(range(1, 14))),
    "early": (TIC, [6, 7]),
    "reserve": (TIC, [33, 34]),
    "fast": (TIC, [33, 34]),
}


def retrieve(key, url, params, magic):
    import requests

    C.mkdir(exist_ok=True, parents=True)
    f = C / key
    if not f.exists():
        for k in range(5):
            try:
                r = requests.get(url, params=params, timeout=(20, 90))
                r.raise_for_status()
                if not r.content.lstrip().startswith(magic):
                    raise ValueError(r.content[:100])
                if magic == b"{":
                    assert len(r.json()["data"]) > 0
                if magic == b"SIMPLE":
                    from astropy.io import fits

                    assert len(r.content) % 2880 == 0
                    with fits.open(io.BytesIO(r.content)) as h:
                        assert "TIME" in h[1].columns.names
                        assert len(h[1].data) > 500
                f.write_bytes(r.content)
                break
            except (
                requests.RequestException,
                ValueError,
                AssertionError,
                OSError,
            ) as exc:
                print(key, k, str(exc)[:140], flush=True)
                if k == 4:
                    raise
                time.sleep(2 + 2 * k)
    return f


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
    p = retrieve(
        str(tic) + ".json",
        "https://mast.stsci.edu/api/v0/invoke",
        {"request": json.dumps(q)},
        b"{",
    )
    items = [
        o["obs_id"]
        for o in json.loads(p.read_bytes())["data"]
        if o["provenance_name"] == "SPOC"
    ]
    return items


def file(tic, n, names, suffix="_lc.fits", fast=False):
    tail = "a_fast" if fast else "s"
    choices = [
        s for s in names if f"-s{n:04d}-{tic:016d}-" in s and s.endswith("-" + tail)
    ]
    assert len(choices) == 1, (tic, n, choices)
    name = choices[0] + (suffix.replace("_", "-", 1) if fast else suffix)
    return retrieve(
        name,
        "https://mast.stsci.edu/api/v0.1/Download/file/",
        {"uri": "mast:TESS/product/" + name},
        b"SIMPLE",
    )


def one(tic, n, names, fast=False):
    from astropy.io import fits

    p = file(tic, n, names, fast=fast)
    with fits.open(p, memmap=False) as h:
        assert h[0].header["SECTOR"] == n and h[0].header["TICID"] == tic
        meta = h[1].header
        assert (
            meta["TIMESYS"] == "TDB"
            and meta["BJDREFI"] == 2457000
            and abs(meta["TIMEDEL"] * 86400 - (20 if fast else 120)) < 1
        )
        a = h[1].data
        ok = (
            (a["QUALITY"] == 0)
            & np.isfinite(a["TIME"])
            & (a["PDCSAP_FLUX"] > 0)
            & np.isfinite(a["PDCSAP_FLUX"])
        )
        m = a["TIME"][ok]
        assert np.all(np.diff(m) > 0)
        # Time in seconds from BTJD 1000 to better than 0.01 s.
        t = np.rint((m - 1000) * 86400 * 100).astype("int64")

        def flux(k):
            b = a[k][ok].astype(float)
            return ((b / np.nanmedian(b) - 1) * 1e6).astype("float32")

        out = {
            "t": t,
            "pdc": flux("PDCSAP_FLUX"),
            "sap": flux("SAP_FLUX"),
            "meta": np.array(
                [tic, n, len(a), meta["TIMEDEL"], meta["CROWDSAP"], meta["FLFRCSAP"]]
            ),
        }
        print(
            n,
            len(a),
            len(m),
            np.round(m[[0, -1]], 4),
            round(meta["CROWDSAP"], 5),
            flush=True,
        )
        return out


def pack(key):
    tic, sectors = SAMPLES[key]
    names = products(tic)
    with ThreadPoolExecutor(4) as pool:
        out = list(pool.map(lambda n: one(tic, n, names, key == "fast"), sectors))
    return {
        f"{s}_{name}": a
        for s, d in zip(sectors, out, strict=True)
        for name, a in d.items()
    }


def curves(z, key, kind="pdc"):
    ans = {}
    for s in SAMPLES[key][1]:
        meta = z[f"{s}_meta"]
        assert tuple(meta[:2]) == (SAMPLES[key][0], s)
        ans[s] = (
            z[f"{s}_t"] / (86400 * 100) + 1000,
            z[f"{s}_{kind}"].astype(float),
            meta[3],
        )
    return ans


def packet():
    """Normalized photometry only. Keep independently generated cutouts outside Git."""
    import hashlib

    out = {}
    for key in SAMPLES:
        series = pack(key)
        for name, a in series.items():
            if name.endswith("sap") and key in ("planet", "lens", "fast"):
                continue
            out[key + "_" + name] = a
    from frames import images

    out.update(images(read(out, ["early", "reserve"])))
    # Only products actually used in this extraction, even in a shared cache.
    names = {tic: products(tic) for tic in {v[0] for v in SAMPLES.values()}}
    paths = {file(tic, s, names[tic], fast=(key == "fast"))
             for key, (tic, sectors) in SAMPLES.items() for s in sectors}
    paths.update(file(TIC, s, names[TIC], suffix="_tp.fits")
                 for key in ("early", "reserve") for s in SAMPLES[key][1])
    assert len(paths) == 25
    for path in sorted(paths):
        out["file_" + path.name] = np.array(hashlib.sha256(path.read_bytes()).hexdigest())
    return out


def read(packet, keys, kind="pdc"):
    out = {}
    for key in keys:
        prefix = key + "_"
        subset = {
            k[len(prefix) :]: v for k, v in packet.items() if k.startswith(prefix)
        }
        out.update(curves(subset, key, kind))
    return out


def source_check(write=False):
    f = Path("photometry.npz")
    new = packet()
    if write:
        with f.open("xb") as h:
            np.savez_compressed(h, **new)
    with np.load(f) as z:
        for k in z:
            v = new[k]
            if k.startswith("file_"):
                if v != z[k]:
                    print("file bytes changed, checking arrays separately", k)
            elif v.dtype.kind in "iub":
                np.testing.assert_array_equal(z[k], v, err_msg=k)
            elif v.dtype.kind in "US":
                assert z[k] == v, k
            else:
                np.testing.assert_allclose(z[k], v, atol=2.0e-5, rtol=1.0e-6, err_msg=k)
    print("Re-extraction passed")


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    source_check(p.parse_args().write)
