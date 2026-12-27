"""Archive access with a content-checked cache. Network lives only here.

Every cached file is keyed by a hash of its full query, and a download must
match its promised format before it is cached. Identifiers stay text.
"""

import gzip
import hashlib
import io
import time
import zipfile
from pathlib import Path
from urllib.parse import urljoin

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/nebula-binaries"
ESA = "https://gea.esac.esa.int/"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def _key(tag, text):
    return C / f"{tag}-{hashlib.sha256(text.encode()).hexdigest()[:16]}"


def _session():
    s = requests.Session()
    s.headers["User-Agent"] = "astronomy-research nebula-binaries (github.com/EricHe98/astronomy-research)"
    return s


def tap(query, tag="tap"):
    """Gaia TAP (async). Returns a DataFrame with identifier columns as text."""
    C.mkdir(parents=True, exist_ok=True)
    path = _key(tag, query).with_suffix(".csv")
    if not path.exists():
        s = _session()
        for attempt in range(4):
            try:
                r = s.post(
                    ESA + "tap-server/tap/async",
                    data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
                              QUERY=query, PHASE="RUN", MAXREC=1000000),
                    allow_redirects=False, timeout=60,
                )
                r.raise_for_status()
                job = urljoin(ESA, r.headers["Location"])
                for _ in range(300):
                    time.sleep(2)
                    phase = s.get(job + "/phase", timeout=60).text.strip()
                    if phase == "COMPLETED":
                        break
                    if phase == "PENDING":
                        s.post(job + "/phase", data={"PHASE": "RUN"}, timeout=40)
                    if phase in ("ERROR", "ABORTED"):
                        raise ValueError(s.get(job + "/error", timeout=50).text[-1200:])
                else:
                    raise TimeoutError(job)
                r = s.get(job + "/results/result", timeout=300)
                r.raise_for_status()
                break
            except (requests.RequestException, TimeoutError, ValueError):
                if attempt == 3:
                    raise
                time.sleep(5 * (attempt + 1))
        if r.content.lstrip().startswith(b"<"):
            raise ValueError(r.text[:500])
        path.write_bytes(r.content)
    dtypes = {c: str for c in ("source_id", "dr3_source_id", "source_id_secondary",
                                "solution_id", "transit_id")}
    head = pd.read_csv(path, nrows=0).columns
    return pd.read_csv(path, dtype={k: v for k, v in dtypes.items() if k in head},
                       low_memory=False)


def vizier(source, extra=None):
    """Full VizieR table as TSV from the Harvard mirror, comments stripped."""
    C.mkdir(parents=True, exist_ok=True)
    params = {"-source": source, "-out.all": "", "-out.max": 100000}
    params.update(extra or {})
    path = _key("viz", repr(sorted(params.items()))).with_suffix(".tsv")
    if not path.exists():
        s = _session()
        for attempt in range(10):
            try:
                r = s.get(VIZIER, params=params, timeout=180)
                r.raise_for_status()
                if b"#Table" in r.content or b"#RESOURCE" in r.content:
                    break
                raise ValueError(r.text[:300])
            except (requests.RequestException, ValueError):
                if attempt == 9:
                    raise
                time.sleep(5 * (attempt + 1))
        path.write_bytes(r.content)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    body = [z for z in lines if not z.startswith("#") and z.strip()]
    # Under the header VizieR puts a units row, then a dashed separator.
    assert set(body[2]) <= set("- \t"), body[2][:120]
    kept = [body[0]] + body[3:]
    return pd.read_csv(io.StringIO("\n".join(kept)), sep="\t", dtype=str)


def fetch(url, tag, params=None, check=None):
    """Cached GET returning bytes; `check` must appear in the payload."""
    C.mkdir(parents=True, exist_ok=True)
    path = _key(tag, url + repr(sorted((params or {}).items())))
    if not path.exists():
        s = _session()
        last = None
        for attempt in range(10):
            try:
                r = s.get(url, params=params, timeout=180)
                r.raise_for_status()
                if check and check not in r.content:
                    raise ValueError(f"missing {check!r}: {r.content[:200]!r}")
                path.write_bytes(r.content)
                break
            except Exception as e:  # noqa: BLE001 - retry, then surface
                last = e
                if attempt == 9:
                    raise
                time.sleep(5 * (attempt + 1))
        assert path.exists(), last
    return path.read_bytes()


def epochs(kind, ids):
    """Gaia DR4 DataLink epoch product for a batch of source identifiers.

    Missing sources simply don't appear; callers record coverage themselves.
    """
    C.mkdir(parents=True, exist_ok=True)
    ids = [str(i) for i in ids]
    path = _key(kind.lower(), ",".join(ids)).with_suffix(".csv.gz")
    if not path.exists():
        s = _session()
        params = dict(RETRIEVAL_TYPE=kind, ID=",".join(ids), RELEASE="Gaia DR4",
                      FORMAT="csv", DATA_STRUCTURE="DATAMODEL_GAIA", VALID_DATA="false")
        for attempt in range(10):
            try:
                r = s.get(ESA + "data-server/data", params=params, timeout=(20, 300))
                r.raise_for_status()
                b = r.content
                if b.lstrip().startswith(b"<"):
                    raise ValueError(b[:200])
                break  # an empty body means no source in the batch has it
            except Exception:
                if attempt == 9:
                    raise
                time.sleep(3 * (attempt + 1))
        if b.startswith(b"PK"):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                blobs = [z.read(p) for p in z.namelist()
                         if p.endswith((".csv", ".csv.gz"))]
        else:
            blobs = [b]
        parts = []
        for buf in blobs:
            if buf[:2] == b"\x1f\x8b":
                buf = gzip.decompress(buf)
            if b"source_id" not in buf[:1000]:
                continue  # e.g. a readme inside the zip
            parts.append(pd.read_csv(io.BytesIO(buf), dtype=str, low_memory=False))
        a = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame({"source_id": []})
        assert set(a.source_id) <= set(ids)
        a.to_csv(path, index=False, compression={"method": "gzip", "mtime": 0})
    return pd.read_csv(path, dtype=str, low_memory=False)


def epoch_batches(kind, ids, size=25, workers=4):
    from concurrent.futures import ThreadPoolExecutor

    ids = sorted(str(i) for i in ids)
    groups = [ids[i:i + size] for i in range(0, len(ids), size)]
    with ThreadPoolExecutor(workers) as pool:
        parts = list(pool.map(lambda g: epochs(kind, g), groups))
    parts = [p for p in parts if len(p)]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame({"source_id": []})


def cones(rows, radius_arcsec, ra="ra", dec="dec"):
    return " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r[ra]},{r[dec]},{radius_arcsec/3600:.10f}))"
        for _, r in rows.iterrows()
    )
