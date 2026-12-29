"""Acquire the public light curves, preserving the split by sector."""

import hashlib
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits

C = Path("../../data/cache")
BENCH = 267574918
TARGET = 415714190
FILE = {
    14: "2019198215352-0150",
    15: "2019226182529-0151",
    19: "2019331140908-0164",
    9: "2019058134432-0139",
    36: "2021065132309-0207",
    63: "2023069172124-0255",
    90: "2025071122000-0287",
    100: "2026033082000-0302",
}
STAGES = {"bench": [14, 15, 19], "early": [9, 36], "later": [63, 90], "final": [100]}


def get(sector, fast=False, background=False):
    assert not fast or sector in [36, 63, 90, 100]
    tic = BENCH if sector in STAGES["bench"] else TARGET
    t = f"{tic:016d}"
    date, v = FILE[sector].split("-")
    stem = "a_fast-lc" if fast else "s_lc"
    name = f"tess{date}-s{sector:04d}-{t}-{v}-{stem}.fits"
    url = (
        f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{sector:04d}/"
        + "/".join(t[i : i + 4] for i in range(0, 16, 4))
        + "/"
        + name
    )
    f = C / name
    if not f.exists():
        C.mkdir(parents=True, exist_ok=True)
        r = requests.get(url, timeout=(20, 120))
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE")
        f.write_bytes(r.content)
    with fits.open(f) as h:
        assert h[0].header["TICID"] == tic and h[0].header["SECTOR"] == sector
        h1 = h[1].header
        assert h1["BJDREFI"] == 2457000 and h1["TIMESYS"] == "TDB"
        x = h[1].data
        a = np.column_stack(
            [
                x[k].astype(float)
                for k in [
                    "TIME",
                    "PDCSAP_FLUX",
                    "PDCSAP_FLUX_ERR",
                    "SAP_FLUX",
                    "SAP_FLUX_ERR",
                    "SAP_BKG",
                    "MOM_CENTR1",
                    "MOM_CENTR2",
                    "QUALITY",
                ]
            ]
        )
        if background:
            ok = (a[:, 8] == 0) & np.all(np.isfinite(a[:, :3]), axis=1) & (a[:, 2] > 0)
            err = x["SAP_BKG_ERR"].astype(float)
            assert np.all(np.isfinite(err[ok]) & (err[ok] > 0))
            return err[ok], hashlib.sha256(err.astype("<f8").tobytes()).hexdigest()
        meta = np.array([h1[k] for k in ["TIMEDEL", "CROWDSAP", "FLFRCSAP"]])
    return a, meta, hashlib.sha256(a.astype("<f8").tobytes()).hexdigest()


def reduce(a, k):
    ok = (a[:, 8] == 0) & np.all(np.isfinite(a[:, :3]), axis=1) & (a[:, 2] > 0)
    return a[ok, : 3 if k in STAGES["bench"] else 6]


def pack(stage):
    out = {}
    for k in STAGES[stage]:
        a, m, h = get(k)
        out[str(k)] = reduce(a, k)
        out["m" + str(k)] = np.r_[len(a), m]
        out["sha" + str(k)] = h
        print(k, len(a), len(out[str(k)]), m, h[:12])
    np.savez_compressed(stage + ".npz", **out)


def checks():
    import gzip
    import io
    import zipfile

    import pandas as pd
    from astropy.time import Time

    from clock import measure, block
    from predict import data

    out = {}
    for k in [9, 36, 63, 90, 100]:
        out[f"skyerr{k}"], out[f"skysha{k}"] = get(k, background=True)
        if k == 9:
            continue
        cycles = block(measure(data(k))[0])
        a, m, h = get(k, True)
        use = reduce(a, k)
        t, c, w, s = measure(use, dt=m[0], cycles=cycles)
        np.testing.assert_array_equal(block(t), cycles)
        out["fast" + str(k)] = np.column_stack([t, c, w, s])
        out["sha" + str(k)] = h
        out["used" + str(k)] = [len(a), len(use)]
    sid = "3549471753507182592"
    p = C / "gaia80.csv"
    if not p.exists():
        r = requests.get(
            "https://gea.esac.esa.int/data-server/data",
            params={
                "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
                "ID": sid,
                "RELEASE": "Gaia DR4",
                "FORMAT": "csv",
                "DATA_STRUCTURE": "DATAMODEL_GAIA",
                "VALID_DATA": "false",
            },
            timeout=60,
        )
        r.raise_for_status()
        b = r.content
        if b.startswith(b"PK"):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                b = next(
                    z.read(k) for k in z.namelist() if k.endswith((".csv", ".csv.gz"))
                )
        if b.startswith(b"\x1f\x8b"):
            b = gzip.decompress(b)
        if b"source_id" not in b[:100]:
            raise ValueError("invalid Gaia response")
        p.write_bytes(b)
    a = pd.read_csv(p, dtype={"source_id": str})
    assert (a.source_id == sid).all()
    t = (
        Time(a.g_obs_time.to_numpy() + 2455197.5, format="jd", scale="tcb").tdb.jd
        - 2459000
    )
    out["gaia"] = np.column_stack(
        [t, a.g_obs_time, a.g_n_obs, a.g_flux, a.g_flux_error]
    )
    out["id"] = a.transit_id.to_numpy(dtype=np.int64)
    np.savez_compressed("checks.npz", **out)


if __name__ == "__main__":
    import sys

    if sys.argv[1] == "checks":
        checks()
    else:
        pack(sys.argv[1])
