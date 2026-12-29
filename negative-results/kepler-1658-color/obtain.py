"""Retrieve only the predeclared public sample using stable MAST product roots."""

from pathlib import Path
import argparse, time, csv, io
from concurrent.futures import ThreadPoolExecutor
import requests
import numpy as np
from astropy.io import fits

BASE = Path(__file__).resolve().parent
CACHE = BASE.parents[1] / "data/cache/color"
QUARTERS = """2009131105131 2009166043257 2009259160929 2009350155506 2010078095331
2010174085026 2010265121752 2010355172524 2011073133259 2011177032512 2011271113734
2012004120508 2012088054726 2012179063303 2012277125453 2013011073258 2013098041711
2013131215648""".split()


def catalog():
    with (BASE / "sample.csv").open() as fp:
        return {r["star"]: r for r in csv.DictReader(fp)}


TARGET = "Kepler-1658"


def keys(stage):
    for k, row in catalog().items():
        if (stage == "control") != (k != TARGET):
            continue
        key = f"{int(row['kic']):09d}"
        if stage != "reserve":
            for i, (yes, stamp) in enumerate(
                zip(row["quarters"], QUARTERS, strict=True)
            ):
                if i == 4 and k in ("Kepler-4", "TrES-2", "Kepler-12"):
                    stamp = "2010009091648"
                if int(yes):
                    yield k, "K", i, f"mast:Kepler/url/missions/kepler/lightcurves/{key[:4]}/{key}/kplr{key}-{stamp}_llc.fits"
        if k == TARGET and stage == "early":
            for q, stamps in {
                2: "2009201121230 2009231120729 2009259162342",
                4: "2010078100744",
                7: "2010296114515 2010326094124 2010355172524",
                8: "2011024051157 2011053090032 2011073133259",
            }.items():
                for stamp in stamps.split():
                    yield k, "S", q, f"mast:Kepler/url/missions/kepler/lightcurves/{key[:4]}/{key}/kplr{key}-{stamp}_slc.fits"
        for p in row["sectors"].split():
            j = int(p.split("-")[1][1:])
            if k == TARGET and (j >= 74) != (stage == "reserve"):
                continue
            yield k, "T", j, "mast:TESS/product/" + p + "_lc.fits"


def file(key):
    return CACHE / key[-1].split("/")[-1]


def read(key):
    k, mission, block, uri = key
    row = catalog()[k]
    kep = mission != "T"
    with fits.open(file(key), memmap=False) as f:
        h = f[0].header
        g = f[1].header
        assert int(h["KEPLERID" if kep else "TICID"]) == int(
            row["kic" if kep else "tic"]
        )
        assert h["QUARTER" if kep else "SECTOR"] == block
        assert g["TIMESYS"] == "TDB"
        assert 0 < g["CROWDSAP"] <= 1
        d = f[1].data
        bjd = g["BJDREFI"] + g.get("BJDREFF", 0.0)
        quality = d["SAP_QUALITY" if kep else "QUALITY"]
        m = np.stack(
            [
                d["TIME"] + bjd,
                d["PDCSAP_FLUX"],
                d["PDCSAP_FLUX_ERR"],
                d["SAP_FLUX"],
                d["SAP_FLUX_ERR"],
                quality,
            ],
            axis=1,
        ).astype("f8")
        use = (
            (quality == 0)
            & np.all(np.isfinite(m), axis=1)
            & (m[:, 2] > 0)
            & (m[:, 4] > 0)
        )
        return m[use], np.array(
            [g["TIMEDEL"], g["CROWDSAP"], g["FLFRCSAP"], len(m), np.sum(use)]
        )


def get(key):
    p = file(key)
    if not p.exists():
        for j in range(5):
            try:
                r = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file/",
                    params={"uri": key[-1]},
                    timeout=(16, 110),
                )
                r.raise_for_status()
                with fits.open(io.BytesIO(r.content)) as f:
                    assert f[1].data["TIME"].size == f[1].header["NAXIS2"]
                p.write_bytes(r.content)
                break
            except Exception as e:
                if j == 4:
                    raise
                time.sleep(3 * (1 + j))
    _, info = read(key)
    return key[:3], info


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["control", "early", "reserve"])
    args = parser.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        jobs = [pool.submit(get, key) for key in keys(args.stage)]
        fail = []
        for i, job in enumerate(jobs):
            try:
                k, info = job.result()
                if i % 10 == 0:
                    print(i, k, info, flush=True)
            except Exception as ex:
                fail.append((i, str(ex)))
                print(i, repr(ex)[:180], flush=True)
        if fail:
            raise RuntimeError(fail[:5])
        print("complete", len(jobs))
