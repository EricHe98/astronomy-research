"""Gaia DR4 epoch astrometry acquisition. Raw files go in the ignored cache."""

import gzip, io, zipfile, time, hashlib
import numpy as np
import pandas as pd
import requests
from obtain import CACHE
from concurrent.futures import ThreadPoolExecutor

IDS = {
    6964043: "2077220873562497408",
    5653126: "2075086790222447232",
    5731312: "2073820874376609536",
    8023317: "2126846231364705280",
}
BENCH = "292069737612587648"
ESA = "https://gea.esac.esa.int/"
FIELD = """select top 8000 g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,f.has_epoch_astrometry
from gaiadr4.gaia_source g join gaiadr4.all_source_flags f on g.source_id=f.source_id
where g.phot_g_mean_mag between 12.8 and 14.8 and
1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',298.251818,40.903577,0.5)) order by g.source_id"""


def tap(query):
    CACHE.mkdir(exist_ok=True, parents=True)
    fn = CACHE / (hashlib.sha256(query.encode()).hexdigest()[:20] + ".csv")
    if not fn.exists():
        response = requests.post(
            ESA + "tap-server/tap/async",
            data={
                "LANG": "ADQL",
                "REQUEST": "doQuery",
                "FORMAT": "csv",
                "QUERY": query,
                "PHASE": "RUN",
            },
            allow_redirects=False,
            timeout=60,
        )
        response.raise_for_status()
        job = response.headers["Location"].replace("http:", "https:")
        for _ in range(180):
            time.sleep(4)
            r = requests.get(job + "/phase", timeout=45)
            r.raise_for_status()
            if r.text.strip() == "COMPLETED":
                break
            if r.text.strip() in ("ERROR", "ABORTED"):
                raise ValueError(requests.get(job + "/error", timeout=45).text[:800])
        else:
            raise TimeoutError(job)
        r = requests.get(job + "/results/result", timeout=90)
        r.raise_for_status()
        assert "source_id" in r.text.splitlines()[0].lower()
        fn.write_bytes(r.content)
    return pd.read_csv(fn, dtype={"source_id": str})


def controls():
    f = tap(FIELD)
    assert len(f) < 8000
    t = f[f.source_id == IDS[5731312]].iloc[0]
    g = f[
        f.has_epoch_astrometry & f.bp_rp.notna() & ~f.source_id.isin(IDS.values())
    ].copy()
    g["distance"] = ((g.phot_g_mean_mag - t.phot_g_mean_mag) / 0.35) ** 2 + (
        (g.bp_rp - t.bp_rp) / 0.25
    ) ** 2
    assert len(g) >= 120
    return g.sort_values(["distance", "source_id"]).iloc[:120]


def get(ids,kind="EPOCH_ASTROMETRY"):
    CACHE.mkdir(exist_ok=True, parents=True)
    fn = CACHE / (
        ("astro" if kind=="EPOCH_ASTROMETRY" else kind) + hashlib.sha256(",".join(ids).encode()).hexdigest()[:20] + ".bin"
    )
    for i in range(5):
        try:
            if fn.exists():
                raw = fn.read_bytes()
            else:
                r = requests.get(
                    ESA + "data-server/data",
                    params={
                        "RETRIEVAL_TYPE": kind,
                        "ID": ",".join(ids),
                        "RELEASE": "Gaia DR4",
                        "FORMAT": "csv",
                        "DATA_STRUCTURE": "DATAMODEL_GAIA",
                        "VALID_DATA": "false",
                    },
                    timeout=(20, 210),
                )
                r.raise_for_status()
                raw = r.content
            if raw.startswith(b"PK"):
                with zipfile.ZipFile(io.BytesIO(raw)) as z:
                    chunks = [
                        z.read(f)
                        for f in z.namelist()
                        if f.endswith((".csv", ".csv.gz"))
                    ]
            else:
                chunks = [raw]
            d = pd.concat(
                [
                    pd.read_csv(
                        io.BytesIO(
                            gzip.decompress(x) if x.startswith(b"\x1f\x8b") else x
                        ),
                        dtype={"source_id": str, "transit_id": str},
                    )
                    for x in chunks
                ],
                ignore_index=True,
            )
            assert set(d.source_id) == set(ids)
            if not fn.exists():
                fn.write_bytes(raw)
            return d
        except Exception:
            if i == 4 or fn.exists():
                raise
            time.sleep(4 * (i + 1))


def comparison():
    ids = list(controls().source_id)
    with ThreadPoolExecutor(3) as ex:
        return pd.concat(
            list(ex.map(get, [ids[i : i + 6] for i in range(0, len(ids), 6)])),
            ignore_index=True,
        )


if __name__ == "__main__":
    import sys

    if sys.argv[1] == "field":
        print(controls().iloc[[0, -1]])
        print("Control transits", len(comparison()))
    if sys.argv[1] == "bench":
        print("Benchmark transits", len(get([BENCH])))
    if sys.argv[1] == "targets":
        print(get(list(IDS.values())).groupby("source_id").size())
