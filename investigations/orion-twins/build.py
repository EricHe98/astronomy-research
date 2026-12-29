"""Rebuild the compact ledger from public inputs. This is the only network entry point."""

import os

for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
from obtain import legacy, wise, objects, gaia, ztf, days, cube, C
import numpy as np
from astropy.time import Time
import hashlib
from space import extract
from timings import stats
from localization import difference
from trials import translate
from infrared import reduce_frames
from independent import ir_null
from pathlib import Path


def digest(*values):
    h = hashlib.sha256()
    for v in values:
        a = np.array(v, copy=True)
        if a.dtype.kind == "f":
            a[np.isnan(a)] = np.nan
        h.update(str(a.shape).encode())
        h.update(a.astype(a.dtype.newbyteorder("<")).tobytes())
    return h.hexdigest()


def save(out):
    data = {}

    def table(k, d):
        for c in d:
            a = d[c].to_numpy()
            data[k + "_" + c] = a.astype("U") if a.dtype.kind in "OS" else a

    table("old", legacy())
    for name in objects:
        table("w" + name, wise(name))
    g = gaia()
    for b in ("g", "bp", "rp"):
        a = g[b + "_obs_time"].to_numpy()
        k = np.isfinite(a)
        g[b + "_t"] = np.nan
        g.loc[k, b + "_t"] = (
            Time(2455197.5 + a[k], format="jd", scale="tcb").tdb.jd - 2450000
        )
    table("gaia", g.drop(columns=["solution_id", "source_id"]))
    z = ztf()
    assert (z.oid == 408204400007673).all()
    z["t"] = days(z.hjd, "hjd")
    table("ztf", z[["t", "hjd", "mag", "magerr", "catflags", "limitmag", "exptime"]])
    for name in ("par", "jw", "bd"):
        for s in ([6, 32] if name != "bd" else [6, 32, 98, 110]):
            k = f"{name}{s}_"
            t, y, img, p, Q, pos, xy, wt = extract(name, s)
            raw = cube(name, s)
            data[k + "source"] = digest(*raw[:4])
            data[k + "t"] = t
            data[k + "y"] = y
            print(name, s, len(t), flush=True)
            if name != "bd":
                continue
            events = stats(t, y, s).query("phot==0")
            data.update(
                {
                    k + "image": difference(t, img, events),
                    k + "psf": p,
                    k + "nei": Q,
                    k + "pos": pos,
                    k + "xy": xy,
                }
            )
            for test, change in [("static", 0), ("moving", 2.6)]:
                data[k + test] = translate(t, y, s, change)
    d, tab, f = reduce_frames()
    table(
        "ir",
        d[
            [
                "scan_id",
                "frame_num",
                "mjd_obs",
                "band",
                "qual_frame",
                "night",
                "h",
                "j",
                "t",
            ]
        ],
    )
    table("stars", tab[["ra", "dec", "w1mpro", "w2mpro", "nearby"]])
    data["forced"] = f
    data["signs"] = ir_null(d, f)
    # Changing processing stamps should not break an identical TESS replay.
    raw = sorted(
        [
            p
            for p in C.iterdir()
            if p.name in ("gaia-epoch.csv", "ztf_dr24.csv", "ibe.csv")
            or p.suffix in (".tsv", ".tbl", ".fits")
        ]
    )
    data["archives"] = np.array(
        [[p.name, hashlib.sha256(p.read_bytes()).hexdigest()] for p in raw]
    )
    from infrared import stripe

    data["strips"] = np.array(
        [
            digest(stripe(r)["f"], stripe(r)["xy"], stripe(r)["zp"])
            for r in d.itertuples()
        ]
    )
    np.savez_compressed(out, **data)


if __name__ == "__main__":
    import sys

    save(Path(sys.argv[1]))
