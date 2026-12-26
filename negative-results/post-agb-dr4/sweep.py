"""Finish the saturation census, reopening no field rejected at the core."""

import re
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby

import pandas as pd

from archive import C, inventory, names, priority
from cloud import fetch
from extract import measure
from scene import scene

EXTRA = ["P113", "P024", "P014", "P018"]


def order(urls):
    # Interleave detectors and releases. Examine one of each first.
    def key(u):
        return (u.split("/spherex/")[1].split("/")[0], re.search(r"D([1-6])_spx", u)[1])

    groups = [list(g) for _, g in groupby(sorted(urls, key=key), key)]
    return [g[i] for i in range(max(map(len, groups))) for g in groups if i < len(g)]


def screen(n, pool, first):
    path = C / n / "fits.csv"
    if path.exists():
        return
    urls = order(inventory(n))
    sc = scene(n, target_only=True)
    rows = []
    for start in [0, *range(12, len(urls), 32)]:
        block = urls[start : start + (12 if start == 0 else 32)]
        list(pool.map(fetch, [(n, u) for u in block]))
        for u in block:
            f = (C / n / "spx" / u.split("/")[-1]).with_suffix(".cut")
            rows.append(measure(f, sc, flags_only=True))
        if any(t["status"] == "saturated" for t in rows):
            break
        if first:
            return
    d = pd.DataFrame(rows)
    assert d.id.is_unique
    d.to_csv(path, index=False)
    print(n, len(d), len(urls), d.status.value_counts().to_dict(), flush=True)


if __name__ == "__main__":
    from spectra import pilot

    assert not pilot(), "Pilot passed, revisit temperature eligibility"
    targets = sys.argv[1:] or [n for n in names if n not in priority + EXTRA]
    assert not set(targets) & set(priority + EXTRA)
    with ThreadPoolExecutor(14) as pool:
        for first in [True, False]:
            for n in targets:
                try:
                    screen(n, pool, first)
                except Exception as e:
                    print("ERROR", n, repr(e), flush=True)
    assert all((C / n / "fits.csv").exists() for n in targets)
