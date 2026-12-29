"""External orientation and brightness checks. Neither supplies a Gaia fit parameter."""

import numpy as np
import pandas as pd
from obtain import C, download, TARGET


def ground(j):
    id = [95965505, 141998329][j]
    p = download(
        C / f"asas-{id}.csv",
        f"https://asassn-v3.ifa.hawaii.edu/v3/stars/{id}/lc",
        dict(band="all", cols="lean", rows="all", aperture="default", format="csv"),
        b"# ",
    )
    assert f'"star_id":{id}' in p.read_text(encoding="utf8")
    d = pd.read_csv(p, comment="#").rename(
        columns={
            "native_quality": "quality",
            "flux_mjy": "flux",
            "flux_err_mjy": "flux_err",
        }
    )
    assert d.bjd.is_unique
    d["mjd"] = d.bjd - 2400000.5
    return d[(d.quality == 0) & (d.flux_err > 0) & np.isfinite(d.flux)]


def match(d, x):
    # Compare ranks by band. Group both cameras and the star by observing night.
    z = []
    for f, b in d.groupby("band"):
        h = b[(b.mjd >= x.mjd.min() - 0.25) & (b.mjd <= x.mjd.max() + 0.25)]
        used = set()
        for i in x.sort_values("mjd").itertuples():
            w = h[abs(h.mjd - i.mjd) < 0.25]
            if not len(w) or used.intersection(w.index):
                continue
            used.update(w.index)
            z.append(
                [i.sid, i.tid, i.mjd, i.mag, f, w.mjd.median(), w.flux.median(), len(w)]
            )
    return pd.DataFrame(z, columns="sid tid mjd mag band gtime flux n".split())


def sphere():
    from astropy.io import fits

    for s in ["10.200", "09.802", "11.858"]:
        fid = "ADP.2026-02-23T12:53:" + s
        p = download(
            C / (fid.replace(":", "_") + ".fits"),
            "https://dataportal.eso.org/dataPortal/file/" + fid,
            {},
            b"SIMPLE",
        )
        with fits.open(p) as h:
            yield fid, h
