"""Reconstruct the nightly optical check from Gaia DR4 and the public IRSA DR24 archive."""

import argparse
import io
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests

C = Path("../../data/cache")

U = "https://ipac-irsa-ztf.s3.us-east-1.amazonaws.com/ztf/enhanced/dr24/lc/hats/ztf_dr24_lc-hats/dataset/Norder=6/Dir=30000/Npix=30366/part0.snappy.parquet"
size = 656657751


def block(x, n):
    if n > 26000000:
        return b"".join(
            block(x + i, min(26000000, n - i)) for i in range(0, n, 26000000)
        )
    p = C / f"ztf-{x}-{n}.bin"
    if not p.exists():
        r = requests.get(U, headers={"Range": f"bytes={x}-{x + n - 1}"}, timeout=50)
        r.raise_for_status()
        assert (
            r.status_code == 206
            and len(r.content) == n
            and r.headers["Content-Range"] == f"bytes {x}-{x + n - 1}/{size}"
        )
        p.write_bytes(r.content)
    return p.read_bytes()


class Slice(io.RawIOBase):
    def __init__(self):
        self.off = 0

    def seek(self, offset, whence=0):
        self.off = ({0: 0, 1: self.off, 2: size}[whence]) + offset
        return self.off

    def tell(self):
        return self.off

    def readable(self):
        return True

    def seekable(self):
        return True

    def read(self, n=-1):
        if n < 0:
            n = size - self.off
        data = block(self.off, n)
        self.off += len(data)
        return data


def ground():
    foot = block(size - 65536, 65536)
    n = int.from_bytes(foot[-8:-4], "little") + 8
    if n > len(foot):
        foot = block(size - n, n)
    meta = pq.read_metadata(io.BytesIO(b"PAR1" + foot[-n:]))
    f = pq.ParquetFile(Slice(), metadata=meta, pre_buffer=False)
    g = f.read_row_group(
        2,
        columns=["objectid", "filterid", "objra", "objdec", "nepochs"],
        use_threads=False,
    ).to_pandas()
    z = np.hypot(g.objra - 277.48703, g.objdec - 1.24616) * 3600
    ii = np.nonzero(z < 2)[0]
    q = f.read_row_group(
        2,
        columns=["lightcurve.hmjd", "lightcurve.mag", "lightcurve.catflags"],
        use_threads=False,
    )
    t = q.take(ii).to_pylist()
    out = []
    for (_, v), r in zip(g.iloc[ii].iterrows(), t, strict=True):
        a = pd.DataFrame(r["lightcurve"])
        assert len(a) == v.nepochs
        a["id"] = int(v.objectid)
        a["band"] = int(v.filterid)
        out.append(a)
    d = pd.concat(out).sort_values("hmjd")
    assert len(d) == 1623 and len(ii) == 4
    return d


def nightly():
    C.mkdir(parents=True, exist_ok=True)
    p = C / "serpens-epoch.csv"
    if not p.exists():
        r = requests.get(
            "https://gea.esac.esa.int/data-server/data",
            params={
                "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
                "ID": "4273720234523649408",
                "RELEASE": "Gaia DR4",
                "DATA_STRUCTURE": "DATAMODEL_GAIA",
                "FORMAT": "csv",
                "VALID_DATA": "true",
            },
            timeout=70,
        )
        r.raise_for_status()
        assert r.content.startswith(b"solution_id,")
        p.write_bytes(r.content)
    z = ground()
    print(z.groupby(["id", "catflags"]).size())
    d = z[z.catflags == 0].copy()
    d["night"] = np.floor(d.hmjd)
    d = (
        d.groupby(["id", "night"])
        .agg(mjd=("hmjd", "median"), mag=("mag", "median"), band=("band", "first"))
        .reset_index()
    )
    d["band"] = d.band.map({1: "g", 2: "r"})
    x = pd.read_csv(C / "serpens-epoch.csv").dropna(subset=["g_obs_time", "g_mag"])
    assert len(x) == 91 and (x.source_id == 4273720234523649408).all()
    x["night"] = np.floor(x.g_obs_time) + 55197
    x["mjd"] = x.g_obs_time + 55197
    x = (
        x.groupby("night")
        .agg(mjd=("mjd", "median"), mag=("g_mag", "median"))
        .reset_index()
    )
    x["band"] = "G"
    x["id"] = 4273720234523649408
    y = pd.concat([d, x], ignore_index=True)
    assert len(y) == 825
    return y[["id", "band", "mjd", "mag"]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    x = nightly()
    if args.write:
        x.to_csv("optical.csv", index=False, lineterminator="\n", float_format="%.8f")
    else:
        pd.testing.assert_frame_equal(
            pd.read_csv("optical.csv"), x, check_dtype=False, atol=6e-9, rtol=0
        )
        print("Nightly measurements agree.")
