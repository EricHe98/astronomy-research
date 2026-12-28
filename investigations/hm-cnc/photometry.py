"""Reduce Munday+ Table C1 to timing residuals and one correlated error per night."""

import hashlib
import io
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pypdf
import requests

from verify import DAY, P, optical


def main():
    f = Path("../../data/cache/2211.09834.pdf")
    if not f.exists():
        r = requests.get("https://arxiv.org/pdf/2211.09834v1", timeout=90)
        r.raise_for_status()
        f.write_bytes(r.content)
    print(hashlib.sha256(f.read_bytes()).hexdigest())
    lines = "\f".join(
        p.extract_text(extraction_mode="layout")
        for p in pypdf.PdfReader(io.BytesIO(f.read_bytes())).pages
    ).splitlines()
    vals = []
    for line in lines:
        if not re.match(r"\s*5\d{4}\.\d{6}\s+0.\d+", line):
            continue
        a = line.split()
        tm = float(a[0])
        off = {"u’": 0.0087, "r’": -0.0023}.get(a[-1], 0.0)
        y = ((optical((tm - 55849) * DAY) + 0.5) % 1 - 0.5 - off) * P
        vals.append([tm, int(np.floor(tm + 0.5)), y, float(a[1]) * DAY])
    assert len(vals) == 143
    data = pd.DataFrame(vals, columns=["bmjd", "night", "delay", "stat"])
    out = []
    for night, g in data.groupby("night"):
        w = g.stat**-2
        out.append(
            [
                np.average(g.bmjd, weights=w),
                len(g),
                np.average(g.delay, weights=w),
                w.sum() ** -0.5,
            ]
        )
    pd.DataFrame(out, columns=["bmjd", "rows", "delay", "stat"]).to_csv(
        "optical.csv", float_format="%.7f", index=False, lineterminator="\n"
    )


if __name__ == "__main__":
    main()
