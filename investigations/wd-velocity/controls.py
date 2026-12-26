"""Positive, slowly rotating and untouched controls for the velocity search."""

import re
from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace

import numpy as np
import pandas as pd
import requests
from archive import P, S, sha, tag
from pypdf import PdfReader
from velocities import measure, read


def mmt():
    # Published Table 1 observations. No published solution enters the scan.
    for key in ["1103.2354", "1109.6339"]:
        f = P / (key + ".pdf")
        if not f.exists():
            r = requests.get("https://arxiv.org/pdf/" + key, timeout=60)
            r.raise_for_status()
            f.write_bytes(r.content)
        print(key, sha(f))
        page = PdfReader(f).pages[1].extract_text().replace("−", "-")
        table = page.split("Table 1. Radial Velocity Measurements")[-1]
        m = re.findall(r"^(\d+\.\d+)\s+(-?[\d.]+)\s*±\s*([\d.]+)", table, re.M)
        assert len(m) == 21
        t, v, err = np.array(m, float).T
        # Papers give nominal exposure durations and report initial longer exposures.
        # Use a fixed duration per series, absorbed in its free velocity amplitude.
        yield (
            tag(key),
            pd.DataFrame(
                dict(t=t * 86400, v=v, err=err, s=480.0 if key == "1103.2354" else 300.0, good=True)
            ),
        )


def inject_one(row):
    seq = read(S / row.FILE, row)
    if not seq:
        return []
    rng = np.random.default_rng(int(row.tag, 16))
    out = []
    t = np.array([s[0] for s in seq])
    s = np.array([s[1] for s in seq])
    times = (t - t[0])[:, None] + s[:, None] * ((np.arange(25) + 0.5) / 25 - 0.5)
    for j, (lo, hi) in enumerate([(30, 50), (30, 50), (70, 160), (160, 360), (18, 30), (50, 60)]):
        period = rng.uniform(lo, hi)
        K = rng.uniform(350, 450) * (min(1, 60 / period)) ** (1 / 3)
        shift = K * np.cos(times * 2 * np.pi / (60 * period) + rng.uniform(0, 2 * np.pi))
        out.extend(dict(tag=row.tag, trial=j, period=period, K=K, **m) for m in measure(seq, shift))
    return out


if __name__ == "__main__":
    x = pd.read_parquet(P / "sample.parquet")
    x = (
        x[x["set"] == "control"]
        .sort_values(["n", "est", "FILE"], ascending=[False, False, True])
        .drop_duplicates("tag")
    )
    rows = []
    with ProcessPoolExecutor(4) as pool:
        for m in pool.map(
            inject_one, [SimpleNamespace(**d) for d in x.to_dict("records")], chunksize=2
        ):
            rows.extend(m)
    f = P / "injected.csv"
    pd.DataFrame(rows).to_csv(f, index=False, float_format="%.11f", lineterminator="\n")
    print(len(x), len(rows), sha(f))
