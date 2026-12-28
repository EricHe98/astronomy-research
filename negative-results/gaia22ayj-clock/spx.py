"""SPHEREx reproducible subimages using the existing repository's range reader."""

import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import chdir
from pathlib import Path

import numpy as np
from astropy.table import Table
from infrared import IRSA, POS, C

SP = C / "spx"
SP.mkdir(exist_ok=True)
READER = Path(__file__).resolve().parents[2] / "negative-results/spherex-wd-disks"
with chdir(READER):
    sys.path.insert(0, str(READER))
    import cloud
    from archive import get

    sys.path.pop(0)
cloud.C = SP


def products():
    urls = {}
    for rel in ["dr1", "qr3"]:
        p = get(
            C / f"spherex_{rel}-inventory.xml",
            IRSA + "SIA",
            {"COLLECTION": "spherex_" + rel, "POS": "circle 126.360534 -22.536761 0.0006"},
        )
        rows = Table.read(p, format="votable", use_names_over_ids=True)
        for u in rows["access_url"]:
            name = u.split("/")[-1]
            assert name not in urls
            urls[name] = str(u)
    assert len(urls) == 391
    return urls


def grab(item):
    name, url = item
    dst = (SP / name).with_suffix(".cut")
    if dst.exists():
        return
    u = "https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/" + url.split("/ibe/data/spherex/")[1]
    for i in range(4):
        try:
            buf = cloud.image(u, np.array(POS["ayj"]))
            tmp = dst.with_suffix(".tmp")
            tmp.write_bytes(buf)
            tmp.replace(dst)
            return
        except Exception:
            if i == 3:
                raise
            time.sleep(2**i)


if __name__ == "__main__":
    errors = []
    with ThreadPoolExecutor(7) as pool:
        tasks = {pool.submit(grab, item): item[0] for item in products().items()}
        for i, f in enumerate(as_completed(tasks)):
            if (e := f.exception()) is not None:
                print("failed", tasks[f], str(e)[:110], flush=True)
                errors.append(tasks[f])
            if (i + 1) % 50 == 0:
                print(i + 1, "of", len(tasks), flush=True)
    assert not errors, len(errors)
