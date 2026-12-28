"""Build a deterministic archive of derived measurements, decisions and input digests."""

import zipfile
from hashlib import sha256

import numpy as np
import pandas as pd
from astropy.io import fits
from calibrate import photometry
from infrared import ROOT, frames, path
from model import setup
from obtain import TARGET, C
from position import E, N
from pulses import ledger


def tables():
    z = setup(photometry(*next(iter(TARGET.items()))))
    yield (
        "ztf",
        z[
            [
                "oid",
                "expid",
                "filtercode",
                "t",
                "mag",
                "magerr",
                "exptime",
                "night",
                "season",
                "event",
                "limitmag",
                "sep",
            ]
        ],
    )
    for band in [1, 2]:
        rows = []
        for part in [0, 1, 2]:
            d = ledger(band, part, True).assign(part=part)
            files = frames("ayj", part, band)
            d["sha256"] = [
                sha256(fits.getdata(path("ayj", i)).astype("<f4").tobytes()).hexdigest()
                for i in files.itertuples()
            ]
            rows.append(d)
        d = pd.concat(rows, ignore_index=True)
        raw = pd.read_csv(ROOT / "merge.csv")
        raw = raw[raw.band == band].rename(columns={"scan_id": "scan", "frame_num": "frame"})
        r = raw[["scan", "frame", "mjd_obs", "qual_frame"]].merge(
            d, how="left", on=["scan", "frame"], validate="one_to_one"
        )
        assert (r.qual_frame.eq(0) == r.part.isna()).all()
        r["status"] = np.select(
            [r.part.isna(), r.ref.isna(), r.ayj.isna(), r.saa <= 0],
            ["quality", "psf", "geometry", "saa"],
            default="ok",
        )
        yield f"w{band}", r.sort_values("mjd_obs")
    a = pd.read_csv(C / "spx/epoch.csv")
    a["sha256"] = [sha256((C / "spx" / (s + ".cut")).read_bytes()).hexdigest() for s in a.file]
    yield "spx", a
    yield "benchmark", pd.read_csv(ROOT / "CC-1-control-0.csv")
    for name in ["reserve", "all"]:
        arr = np.load(ROOT / f"{name}.npy")
        yield (
            "map_" + name,
            pd.DataFrame(
                dict(
                    e=E.ravel(),
                    n=N.ravel(),
                    **{k: v.ravel() for k, v in zip(("mean", "pulse", "jk", "number"), arr)},
                )
            ),
        )
    sources = [
        C / "dr4.csv",
        C / "Gaia22ayj-dr24.csv",
        ROOT / "gaia110.csv",
        ROOT / "ayj-field.csv",
        C / "neowiser-inventory.csv",
        ROOT / "merge.csv",
        C / "spherex_dr1-inventory.xml",
        C / "spherex_qr3-inventory.xml",
        ROOT / "CC.tbl",
        ROOT / "CC-field.csv",
    ]
    yield (
        "inputs",
        pd.DataFrame(
            [{"file": p.name, "sha256": sha256(p.read_bytes()).hexdigest()} for p in sources]
        ),
    )


if __name__ == "__main__":
    with zipfile.ZipFile(C / "evidence.zip", "w") as archive:
        for name, df in tables():
            raw = df.to_csv(index=False, float_format="%.14g", lineterminator="\n").encode()
            archive.writestr(
                zipfile.ZipInfo(name + ".csv"), raw, compress_type=zipfile.ZIP_DEFLATED
            )
            print(name, len(df))
    print("Review before replacing evidence.zip:", C / "evidence.zip")
