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


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("groups", nargs="+", choices=list(GROUPS))
    for key in p.parse_args().groups:
        d = fetch(key)
        np.savez_compressed(C / (key + ".npz"), **d)
