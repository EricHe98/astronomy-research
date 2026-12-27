"""Subset the same official Gaia DR4 products via public Parquet byte ranges."""

import io
import time
from concurrent.futures import ThreadPoolExecutor
from threading import local

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests

from gaia import C, S

cache = local()
TABLES = {
    "rv": (
        "Spectroscopy/RvsEpochParametersSingle",
        "source_id obs_time_rv rv_validity_flag radial_velocity radial_velocity_error",
    ),
    "ph": (
        "Photometry/EpochPhotometry",
        "source_id g_obs_time g_mag g_flux_over_error g_n_obs transit_proc_flags",
    ),
}


def read(url, chunk=None):
    if not hasattr(cache, "s"):
        cache.s = requests.Session()
    for i in range(4):
        try:
            r = cache.s.get(
                url,
                headers={"Range": "bytes=" + chunk} if chunk else {},
                timeout=(15, 100),
            )
            r.raise_for_status()
            if chunk:
                assert r.status_code == 206
            return r.content
        except (OSError, AssertionError):
            if i == 3:
                raise
            time.sleep(2**i)


def get(sid, kind):
    out = C / f"{kind}{sid}.csv.gz"
    if out.is_file():
        return
    key, want = TABLES[kind]
    base = "https://cdn.gea.esac.esa.int/Gaia/gdr4/" + key + "/"
    path = C / (key.split("/")[-1] + ".txt")
    if not path.is_file():
        path.write_bytes(read(base + "_data_file_sizes.txt"))
    source = int(sid)
    pix = f"{source // 2**59:X}" + np.base_repr((source % 2**59) >> 35, base=4).zfill(
        12
    )
    rows = [
        line.split()
        for line in path.read_text().splitlines()
        if pix.startswith(line.split("region=")[1].split("/")[0])
    ]
    pieces = []

    def metadata(i):
        file, sz = rows[i]
        url = base + file[2:]
        tail = read(url, "-65536")
        n = int.from_bytes(tail[-8:-4], "little") + 8
        if n > len(tail):
            tail = read(url, "-" + str(n))
        assert tail[-4:] == b"PAR1"
        m = pq.read_metadata(io.BytesIO(b"PAR1" + tail))
        return m, url, int(sz), tail[-n:]

    def bounds(g):
        col = g.column(1)
        assert col.path_in_schema == "source_id"
        return col.statistics.min, col.statistics.max

    lo = 0
    hi = len(rows)
    # Row groups are sorted by source_id, possibly split at boundaries.
    while lo < hi:
        i = (lo + hi) // 2
        m, url, sz, tail = metadata(i)
        if bounds(m.row_group(m.num_row_groups - 1))[1] < source:
            lo = i + 1
        else:
            hi = i
    for i in range(lo, len(rows)):
        m, url, sz, tail = metadata(i)
        done = False
        for j in range(m.num_row_groups):
            g = m.row_group(j)
            a, b = bounds(g)
            if a > source:
                done = True
                break
            if b < source:
                continue
            blocks = []
            for c in range(g.num_columns):
                col = g.column(c)
                if col.path_in_schema not in want.split():
                    continue
                start = (
                    col.dictionary_page_offset
                    if col.has_dictionary_page
                    else col.data_page_offset
                )
                end = start + col.total_compressed_size
                if blocks and start - blocks[-1][1] < 256000:
                    blocks[-1][1] = end
                else:
                    blocks.append([start, end])
            # Sparse in-memory file. Read only requested columns in relevant groups.
            stream = io.BytesIO(b"PAR1")
            stream.seek(sz - len(tail))
            stream.write(tail)
            for start, end in blocks:
                buf = read(url, f"{start}-{end - 1}")
                assert len(buf) == end - start
                stream.seek(start)
                stream.write(buf)
            table = pq.ParquetFile(stream).read_row_group(
                j, columns=want.split(), use_threads=False
            )
            import pyarrow.compute as pc

            frame = table.filter(
                pc.equal(table.column("source_id"), source)
            ).to_pandas()
            if not frame.empty:
                frame["product"] = rows[i][0].split("/")[-1]
                pieces.append(frame)
            stream.close()
            if b > source:
                done = True
                break
        if done:
            break
    if not pieces:
        from gaia import gaia

        if (
            kind == "rv"
            and len(rows) > 0
            and gaia("all_source_rvs").set_index("source_id").loc[sid, "rv_nb_transits"]
            == 0
        ):
            print(sid, "no single-epoch RVs", flush=True)
            return
        raise ValueError((pix, sid))
    d = pd.concat(pieces)
    assert set(d.source_id) == {source}
    d.to_csv(out, index=False, compression="gzip")
    print(sid, kind, len(d), flush=True)


def job(x):
    try:
        get(*x)
    except Exception as e:
        raise RuntimeError(f"Missing product {x}") from e


if __name__ == "__main__":
    tasks = [
        (sid, key)
        for sid in S.sort_values("benchmark_d", na_position="last").dr4
        for key in TABLES
    ]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(job, tasks))
