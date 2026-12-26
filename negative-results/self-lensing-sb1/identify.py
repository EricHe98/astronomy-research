"""Cross-match published target lists using J2000 coordinates before opening flux."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from inject import xyz
from orbits import P, parent, tap
from scipy.spatial import cKDTree


def catalogue(secondary=False):
    targets = (
        parent("secondary")
        if secondary
        else pd.concat([parent(), tap("controls").drop_duplicates("source_id")])
    )
    tree = cKDTree(xyz(targets.ra, targets.dec))

    def match(sec):
        out = P / (("second" if secondary else "tic") + f"{sec}.csv")
        if out.exists():
            return
        f = P / "lists" / f"s{sec:04d}.csv"
        f.parent.mkdir(exist_ok=True)
        if not f.exists():
            r = requests.get(
                "https://archive.stsci.edu/hlsps/qlp/target_lists/" + f.name, timeout=180
            )
            r.raise_for_status()
            f.write_bytes(r.content)
        a = pd.read_csv(f, usecols=[0, 1, 2], low_memory=False)
        a.columns = ["tic", "ra", "dec"]
        a = a.apply(pd.to_numeric, errors="coerce").dropna()
        sep, idx = tree.query(xyz(a.ra, a.dec), distance_upper_bound=8 / 206265)
        ok = np.isfinite(sep)
        z = a[ok].copy()
        z["source_id"] = targets.source_id.values[idx[ok]]
        z["d"] = sep[ok] * 206265
        z["sector"] = sec
        z.to_csv(out, index=False)

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(match, range(1, 105)))


def matched(group=None):
    from calibrate import SECONDARY

    extra = group in SECONDARY
    files = sorted(P.glob("second[0-9]*.csv" if extra else "tic[0-9]*.csv"))
    t = pd.concat(pd.read_csv(f) for f in files)
    d = parent("secondary" if extra else "primary")[["source_id", "pmra", "pmdec", "ra", "dec"]]
    a = t.merge(d, on="source_id", suffixes=("", "0"))
    a["sep"] = np.hypot(
        (a.ra - a.ra0) * np.cos(np.deg2rad(a.dec0)) * 3600 + 0.0175 * a.pmra,
        (a.dec - a.dec0) * 3600 + 0.0175 * a.pmdec,
    )
    a = a[a.sep < 1].sort_values(["sep", "sector"]).drop_duplicates(["source_id", "tic"])
    a = a[a.groupby("source_id").tic.transform("size") == 1]
    a = a[a.groupby("tic").source_id.transform("size") == 1]
    return {r.source_id: (int(r.tic), r.sep) for r in a.itertuples()}


if __name__ == "__main__":
    import sys

    extra = "--secondary" in sys.argv
    catalogue(extra)
    print(len(matched("fast" if extra else None)))
