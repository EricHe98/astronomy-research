"""Retrieve public survey photometry without opening the reserved Gaia epochs."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import requests
import pandas as pd
import sys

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
            params=dict(POS=f"CIRCLE {ra} {dec} {2/3600}", FORMAT="csv", COLLECTION="ztf_dr24"),
            timeout=120)
        r.raise_for_status()
        d = pd.read_csv(io.BytesIO(r.content))
        assert {"mjd", "mag", "magerr", "oid", "catflags", "filtercode"} <= set(d) and len(d)
        path.write_bytes(r.content)
    d = pd.read_csv(path)
    print(name, len(d), d.mjd.min(), d.mjd.max(), hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    C.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(ztf, (TARGET if "--train" in sys.argv else BENCH).items()))
