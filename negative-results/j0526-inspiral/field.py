"""Retrospective same-exposure field controls for the independent survey."""

import numpy as np
import pandas as pd
from calibrate import early
from obtain import POS, PS, table


def query():
    x, y = POS["J0526"]
    cols = "objID,detectID,imageID,filterID,obsTime,ra,dec,expTime,psfFlux,psfFluxErr,psfQf,psfQfPerfect,apFlux,apFluxErr,psfMajorFWHM,psfMinorFWHM,psfChiSq"
    a = table(
        "field.csv",
        "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv",
        {"ra": x, "dec": y, "radius": 4 / 60, "pagesize": 100000, "columns": "[" + cols + "]"},
        cols.split(","),
    )
    assert len(a) < 100000 and a.detectID.is_unique and a.objID.eq(PS["J0526"][0]).sum() == 52
    return a


def compare(a, raw, ap=False):
    # Match on frameID across the 4 arcmin cone. Report same-CCD counts.
    flux = "apFlux" if ap else "psfFlux"
    err = flux + "Err"
    x, y = POS["J0526"]
    d = early(raw, ap=ap)
    images = a.set_index("detectID").imageID
    d["image"] = d.detectID.map(images)
    a = a.copy()
    d["frame"] = d.image // 100
    a["frame"] = a.imageID // 100
    a = a[a.frame.isin(d.frame)]
    sep = 3600 * np.hypot((a.ra - x) * np.cos(np.deg2rad(y)), a.dec - y)
    ok = (a.psfQf >= 0.9) & (a.psfQfPerfect >= 0.85) & (a[flux] > 0) & (a[err] > 0) & (sep > 5)
    b = (
        a[ok]
        .sort_values("psfQfPerfect", ascending=False)
        .drop_duplicates(["frame", "objID"])
        .copy()
    )
    group = b.groupby(["objID", "filterID"])[flux]
    b["base"] = group.transform("median")
    b["n"] = group.transform("size")
    b["rel"] = b["base"] / b.filterID.map(d.groupby("filterID")[flux].median())
    b = b[(b.n >= 5) & b.rel.between(0.5, 2)].copy()
    # Star's own comparison level excludes this image.
    r = []
    for _, v in b.groupby(["objID", "filterID"]):
        z = v[flux].values
        back = np.array([np.median(np.delete(z, i)) for i in range(len(z))])
        r.append(pd.Series(z / back - 1, index=v.index))
    b["relres"] = pd.concat(r)
    return correct(d, b), b


def correct(d, b):
    d = d.copy()
    stats = []
    for _, row in d.iterrows():
        v = b[b.frame == row.frame]
        z = v.relres.to_numpy()
        assert len(z) >= 5
        offset = np.median(z)
        diff = z - np.array([np.median(np.delete(z, j)) for j in range(len(z))])
        stats.append(
            [
                len(v),
                sum(v.imageID == row.image),
                offset,
                1.4826 * np.median(abs(diff - np.median(diff))),
            ]
        )
    d[["nctrl", "sameccd", "offset", "scatter"]] = stats
    d["y"] = (d.y + 1) / (1 + d.offset) - 1
    # Robust filter-level scatter with leave-one-star and epoch baselines
    # includes noise in the references, so it is intentionally conservative.
    floor = d.groupby("filterID").scatter.transform("median")
    d["s"] = np.maximum(d.s, np.maximum(floor, d.scatter))
    return d


if __name__ == "__main__":
    import json

    from early import F, arrays, assess
    from obtain import ps

    a = query()
    raw = ps("J0526")
    for ap in (False, True):
        d, b = compare(a, raw, ap)
        print(ap, len(b), b.objID.nunique())
        print(
            d.groupby("filterID")[["nctrl", "sameccd", "offset", "scatter", "s"]].median().round(4)
        )
        print(d.groupby("filterID").nctrl.min())
        print(
            {
                k: round(v["gain"], 2)
                for k, v in assess(d, arrays(d, json.loads(F.read_text()))).items()
            }
        )
