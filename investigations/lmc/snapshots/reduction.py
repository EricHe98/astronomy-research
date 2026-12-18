"""Cache the fixed upstream Roman 1018 reduction. Never read its fitted classifications."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import time

import pyarrow.parquet as pq
import requests

from census import RR, HERE

REV="4cb0683ff2838b86e0657e09fce8caef86cb4100"
BASE="https://huggingface.co/datasets/vishnu597/roman-wfi-lmc-timeseries-variables/resolve/"+REV+"/data/"
FILES=["variables.parquet","visits.parquet"]+[f"lightcurves/part-{i:02d}.parquet" for i in range(5)]


def get(f):
    path=RR/f
    path.parent.mkdir(exist_ok=True,parents=True)
    if not path.exists():
        for i in range(4):
            try:
                resp=requests.get(BASE+f,timeout=80)
                resp.raise_for_status()
                assert resp.content[:4]==resp.content[-4:]==b"PAR1"
                path.write_bytes(resp.content)
                break
            except (AssertionError,requests.RequestException) as exc:
                if i==3:
                    raise RuntimeError("failed "+f) from exc
                time.sleep(2**i)
    tab=pq.ParquetFile(path)
    return dict(path=f,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),rows=tab.metadata.num_rows,
                columns=tab.schema_arrow.names)


if __name__=="__main__":
    with ThreadPoolExecutor(4) as pool:
        inventory=list(pool.map(get,FILES))
    log=HERE/"reduction.json"
    doc=dict(url=BASE,files=inventory)
    if log.is_file():
        assert json.loads(log.read_text())==doc
    else:
        log.write_text(json.dumps(doc,indent=2)+"\n")
    for r in inventory:
        print(r["path"],r["rows"])
    print(inventory[1]["columns"])
