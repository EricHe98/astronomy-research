"""Fetch survey infrared measurements. Only ledger.py defines event scores."""

import gzip
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

root = Path(__file__).resolve().parent
fields = ("source_id", "visits", "J", "H", "K", "W1_2010", "W2_2010",
          "W3_2010", "W4_2010", "aw_ccf", "nvisit_ir")


def write_snapshot(rows):
    def clean(x):
        if isinstance(x, list):
            return [clean(y) for y in x]
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, (str, int)) or x is None:
            return x
        return float(x) if math.isfinite(x) else None

    data = [{k: clean(row[k]) for k in fields if k in row} for row in rows]
    raw = json.dumps(data, allow_nan=False, separators=(",", ":")).encode()
    (root / "ir.json.gz").write_bytes(gzip.compress(raw, mtime=0))


def measure(row):
    from wise import wise, visits

    key, ra, dec = int(row.source_id), row.ra, row.dec
    o = wise(str(key), ra, dec)
    neo = visits(o["neo"], ra, dec)
    r = dict(source_id=key)
    tm, aw = o["2mass"], o["allwise"]
    if len(tm) and tm._r.iloc[0] < 3:
        r.update(K=tm.Kmag.iloc[0], J=tm.Jmag.iloc[0], H=tm.Hmag.iloc[0])
    if len(aw) and aw._r.iloc[0] < 3:
        a = aw.iloc[0]
        r.update(W1_2010=a.W1mag, W2_2010=a.W2mag, W3_2010=a.W3mag,
                 W4_2010=a.W4mag, aw_ccf=str(a.ccf))
    if len(neo) < 10:
        return r
    if "qi_fact" in neo:
        neo = neo[neo.qi_fact >= 0.5]
    neo = neo.sort_values("mjd")
    v = neo.groupby((neo.mjd.diff() > 60).cumsum()).agg(
        mjd=("mjd", "median"), n=("mjd", "size"), w1=("w1mpro", "median"),
        w2=("w2mpro", "median"), e1=("w1sigmpro", "median"),
        e2=("w2sigmpro", "median"), s2=("w2mpro", "std"))
    v = v[v.n >= 3]
    r["nvisit_ir"] = len(v)
    if len(v) >= 5:
        r["visits"] = v.round(3).to_dict("records")
    return r


if __name__ == "__main__":
    src = root / "classified.csv"
    o = pd.read_csv(src if src.exists() else root / "classified.csv.gz")
    ids = set(map(int, json.loads((root / "runs.json").read_text())))
    m = o[o.source_id.isin(ids)]
    assert len(m) == len(ids) and m.source_id.is_unique
    with ThreadPoolExecutor(6) as ex:
        write_snapshot(list(ex.map(measure, m.itertuples())))
