"""Download one preassigned group. No archive or cache access on import."""

from pathlib import Path
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
import time

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/small-stars"
APO = "https://data.sdss.org/sas/dr17/apogee/spectro/redux/dr17/visit/"
PH = "https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/"
WAVE = "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits"


def ph(t, g):
    return f"lte{t:05d}-{g:.2f}-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits"


def stars():
    return pd.read_csv(HERE / "stars.csv", dtype={"Gaia": str}).set_index("KIC")


def visits():
    return pd.read_csv(HERE / "visits.csv")


def get(url):
    import requests

    C.mkdir(exist_ok=True, parents=True)
    p = C / url.split("/")[-1]
    if p.is_file():
        return p
    for i in range(4):
        try:
            with requests.get(url, stream=True, timeout=(15, 100)) as r:
                r.raise_for_status()
                tmp = p.with_suffix(".part")
                with tmp.open("wb") as h:
                    for d in r.iter_content(2**18):
                        h.write(d)
            with tmp.open("rb") as f:
                assert f.read(6) == b"SIMPLE" and tmp.stat().st_size % 2880 == 0
            tmp.replace(p)
            return p
        except (OSError, AssertionError, requests.RequestException):
            if i == 3:
                raise
            time.sleep(2 * (i + 1))


def download(group):
    if group == "models":
        jobs = [PH + WAVE] + [
            PH + "PHOENIX-ACES-AGSS-COND-2011/Z-0.0/" + ph(t, g)
            for t, g in [
                (3300, 5),
                (3700, 4.5),
                (3900, 4.5),
                (4200, 4.5),
                (4500, 4.5),
                (4800, 4.5),
                (5200, 4.5),
                (5500, 4.5),
                (5800, 4.5),
                (6200, 4),
                (6600, 4),
                (7000, 4),
                (7400, 4),
            ]
        ]
    else:
        jobs = [APO + q for q in visits().query("group==@group").path]
    assert jobs and len(set(jobs)) == len(jobs)
    with ThreadPoolExecutor(3) as pool:
        paths = list(pool.map(get, jobs))
    print(group, len(paths), sum(p.stat().st_size for p in paths), flush=True)


if __name__ == "__main__":
    import sys

    for group in sys.argv[1:]:
        download(group)
