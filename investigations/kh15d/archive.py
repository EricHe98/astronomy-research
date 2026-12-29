"""Public observation inventory, byte checks and cache reconstruction."""

import gzip
import hashlib
import io
import json
import re
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

C = Path("../../data/cache/kh15d")
C.mkdir(parents=True, exist_ok=True)
manifest = Path("observations.json.gz")


def fingerprint(data):
    # ESO rewrites the hotfly FITS COMMENT (server version 2.0 or 2.1 and
    # delivery time). All pixel and calibration bytes remain in the hash.
    stable = re.sub(
        rb"(COMMENT processed by hotfly version )2[.][01] on \d{4}-\d{2}-\d{2}T[0-9:.]+ UT",
        rb"\1<server> on <date> UT",
        data,
    )
    return hashlib.sha256(stable).hexdigest()


def digest(p):
    return fingerprint(p.read_bytes())


def inventory():
    return json.loads(gzip.decompress(manifest.read_bytes()))


def download(row):
    path = C / row["file"]
    if path.exists() and digest(path) == row["sha"]:
        return
    for j in range(4):
        try:
            r = requests.get(row["url"], timeout=(20, 180))
            r.raise_for_status()
            b = r.content
            if row["group"] == "gaia":
                if b.startswith(b"PK"):
                    with zipfile.ZipFile(io.BytesIO(b)) as bundle:
                        names = [p for p in bundle.namelist() if p.endswith((".csv", ".csv.gz"))]
                        assert len(names) == 1
                        b = bundle.read(names[0])
                if b.startswith(b"\x1f\x8b"):
                    b = gzip.decompress(b)
            if fingerprint(b) != row["sha"]:
                raise RuntimeError("archive changed: " + path.name)
            path.write_bytes(b)
            break
        except (RuntimeError, requests.RequestException):
            if j == 3:
                raise
            time.sleep(3 * 2**j)


def retrieve():
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(download, inventory()["files"]))


if __name__ == "__main__":
    retrieve()
