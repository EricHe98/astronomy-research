"""Retrieve DR1 coadded spectra from SPARCL and cache them in batches.

The service returns full spectra as JSON, which is slow enough that caching
matters: a batch that already exists on disk doesn't get asked for again.
"""
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from sparcl.client import SparclClient

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
CACHE = os.path.join(ROOT, "data", "raw", "desi", "spectra")
WORKERS = 16
BATCH = 250


def _clients(n=WORKERS):
    out = []
    for _ in range(n):
        for a in range(40):
            try:
                out.append(SparclClient(connect_timeout=30))
                break
            except Exception as e:
                print(f"  client retry {a}: {str(e)[:100]}", flush=True)
                time.sleep(5 * (a + 1))
    return out


def _find(client, targetids):
    records = []
    for i in range(0, len(targetids), 400):
        chunk = [int(x) for x in targetids[i:i + 400]]
        for a in range(8):
            try:
                res = client.find(
                    outfields=["sparcl_id", "targetid", "survey", "redshift"],
                    constraints={"data_release": ["DESI-DR1"], "targetid": chunk},
                    limit=2000)
                records += res.records
                break
            except Exception as e:
                print(f"  find retry {a}: {str(e)[:100]}", flush=True)
                time.sleep(5 * (a + 1))
    return records


def retrieve(rows, name):
    """rows needs targetid and survey. Returns a dict (targetid, survey) -> arrays."""
    os.makedirs(CACHE, exist_ok=True)
    rows = rows.drop_duplicates(["targetid", "survey"]).reset_index(drop=True)
    clients = _clients()
    found = _find(clients[0], rows.targetid.unique())
    want = {(int(r.targetid), r.survey) for r in rows.itertuples()}
    ids = [(r["sparcl_id"], int(r["targetid"]), r["survey"]) for r in found
           if (int(r["targetid"]), r["survey"]) in want]
    # SPARCL can hold more than one coadd for a target and survey; keep the
    # first and record how often that happened rather than hiding it.
    seen, unique = set(), []
    for item in ids:
        if item[1:] not in seen:
            seen.add(item[1:])
            unique.append(item)
    print(f"{name}: {len(rows)} rows, {len(unique)} spectra found, "
          f"{len(ids) - len(unique)} duplicates dropped", flush=True)

    def fetch(args):
        idx, chunk = args
        path = os.path.join(CACHE, f"{name}-{idx:05d}.npz")
        if os.path.exists(path):
            d = np.load(path, allow_pickle=True)
            if len(d["targetid"]) == len(chunk):
                return path
        records = []
        for j in range(0, len(chunk), 10):
            part = chunk[j:j + 10]
            for a in range(40):
                try:
                    res = clients[idx % len(clients)].retrieve(
                        [p[0] for p in part],
                        include=["sparcl_id", "targetid", "survey", "wavelength",
                                 "flux", "ivar", "mask"], limit=500)
                    records += res.records
                    break
                except Exception as e:
                    print(f"  retrieve retry {a}: {str(e)[:100]}", flush=True)
                    time.sleep(5 * (a + 1))
            else:
                raise RuntimeError("SPARCL retrieval kept failing")
        by_id = {r["sparcl_id"]: r for r in records}
        records = [by_id[p[0]] for p in chunk if p[0] in by_id]
        np.savez_compressed(
            path,
            targetid=np.array([r["targetid"] for r in records]),
            survey=np.array([r["survey"] for r in records]),
            wavelength=np.asarray(records[0]["wavelength"], np.float64),
            flux=np.array([r["flux"] for r in records], np.float32),
            ivar=np.array([r["ivar"] for r in records], np.float32),
            mask=np.array([r["mask"] for r in records], np.int32))
        return path

    chunks = [unique[i:i + BATCH] for i in range(0, len(unique), BATCH)]
    with ThreadPoolExecutor(WORKERS) as ex:
        paths = list(ex.map(fetch, enumerate(chunks)))
    if os.environ.get("RETRIEVE_PATHS"):
        return paths
    out = {}
    for path in paths:
        d = np.load(path, allow_pickle=True)
        for i in range(len(d["targetid"])):
            out[(int(d["targetid"][i]), str(d["survey"][i]))] = (
                d["wavelength"], d["flux"][i], d["ivar"][i], d["mask"][i])
    return out
