"""Retrieve public survey photometry without opening the reserved Gaia epochs."""

import hashlib
import io
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/gaia22ayj"
BENCH = {
    "J0538": (84.511375, 19.8841361),
    "J1539": (234.8840, 50.460778),
    "J0651": (102.888908, 28.739825),
}
TARGET = {"Gaia22ayj": (126.36053425081144, -22.536761088903653)}


def ztf(item):
    name, (ra, dec) = item
    path = C / f"{name}-dr24.csv"
    if not path.exists():
        r = requests.get(
            "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
            params={
                "POS": f"CIRCLE {ra} {dec} {2 / 3600}",
                "FORMAT": "csv",
                "COLLECTION": "ztf_dr24",
            },
            timeout=120,
        )
        r.raise_for_status()
        d = pd.read_csv(io.BytesIO(r.content))
        assert {"mjd", "mag", "magerr", "oid", "catflags", "filtercode"} <= set(d) and len(d)
        path.write_bytes(r.content)
    d = pd.read_csv(path)
    print(name, len(d), d.mjd.min(), d.mjd.max(), hashlib.sha256(path.read_bytes()).hexdigest())


def gaia():
    import numpy as np
    from astropy.time import Time

    sid = "5697000580270393088"
    path = C / "dr4.csv"
    if not path.exists():
        for attempt in range(4):
            try:
                r = requests.get(
                    "https://gea.esac.esa.int/data-server/data",
                    params={
                        "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
                        "ID": sid,
                        "RELEASE": "Gaia DR4",
                        "DATA_STRUCTURE": "DATAMODEL_GAIA",
                        "FORMAT": "csv",
                        "VALID_DATA": "false",
                    },
                    timeout=65,
                )
                r.raise_for_status()
                if not r.content.startswith(b"solution_id"):
                    raise ValueError(r.text[:100])
                path.write_bytes(r.content)
                break
            except (ValueError, requests.RequestException):
                if attempt == 3:
                    raise
    a = pd.read_csv(path, dtype={"source_id": str, "transit_id": str})
    assert (a.source_id == sid).all() and a.transit_id.is_unique
    g = a.query("g_n_obs>=5 and g_flux>0 and g_flux_error>0").copy()
    g["t"] = Time(2455197.5 + g.g_obs_time.to_numpy(), format="jd", scale="tcb").tdb.mjd
    g["magerr"] = 2.5 / np.log(10) * g.g_flux_error / g.g_flux
    g["mag"] = g.g_mag
    g["season"] = (np.floor((g.t - 57935) / 365.25) + 2017).astype(int)
    g["exptime"] = 40.0
    assert np.all(np.isfinite(g.t + g.magerr + g.mag))
    print(
        "Gaia G",
        len(a),
        len(g),
        g.t.min(),
        g.t.max(),
        hashlib.sha256(path.read_bytes()).hexdigest(),
    )
    g.sort_values("t")[["transit_id", "t", "mag", "magerr", "season", "exptime", "g_n_obs"]].to_csv(
        HERE / "gaia.csv", index=False
    )


if __name__ == "__main__":
    C.mkdir(exist_ok=True, parents=True)
    if "--gaia" in sys.argv:
        gaia()
        sys.exit()
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(ztf, (TARGET if "--train" in sys.argv else BENCH).items()))
