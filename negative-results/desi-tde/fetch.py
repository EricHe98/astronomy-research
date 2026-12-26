"""Download the public inputs, in parallel byte ranges where the server allows it."""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import requests

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
RAW = os.path.join(ROOT, "data", "raw")

FILES = {
    "desi/agngal_desi.fits": (
        "https://data.desi.lbl.gov/public/dr1/vac/dr1/agngal/v1.0/agngal_desi.fits"
    ),
}


def _range(args):
    url, path, start, end = args
    part = f"{path}.part{start}"
    have = os.path.getsize(part) if os.path.exists(part) else 0
    if have == end - start + 1:
        return part
    headers = {"Range": f"bytes={start + have}-{end}"}
    with requests.get(url, headers=headers, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(part, "ab") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
    if os.path.getsize(part) != end - start + 1:
        raise RuntimeError(f"short range {part}: {os.path.getsize(part)} != {end-start+1}")
    return part


def download(rel, url, workers=12, chunk=256 << 20):
    path = os.path.join(RAW, rel)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    head = requests.head(url, allow_redirects=True, timeout=60)
    head.raise_for_status()
    size = int(head.headers["Content-Length"])
    if os.path.exists(path) and os.path.getsize(path) == size:
        print(f"{rel}: already complete ({size} bytes)")
        return path
    ranges = [(url, path, s, min(s + chunk - 1, size - 1)) for s in range(0, size, chunk)]
    print(f"{rel}: {size/1e9:.2f} GB in {len(ranges)} ranges", flush=True)
    done = 0
    with ThreadPoolExecutor(workers) as ex:
        for part in ex.map(_range, ranges):
            done += 1
            print(f"  range {done}/{len(ranges)} {os.path.basename(part)}", flush=True)
    with open(path, "wb") as out:
        for _, _, s, _ in ranges:
            part = f"{path}.part{s}"
            with open(part, "rb") as f:
                while b := f.read(1 << 22):
                    out.write(b)
            os.remove(part)
    assert os.path.getsize(path) == size
    print(f"{rel}: done ({size} bytes)")
    return path


if __name__ == "__main__":
    names = sys.argv[1:] or list(FILES)
    for n in names:
        download(n, FILES[n])
