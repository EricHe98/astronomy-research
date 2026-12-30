"""Archive products for the two spectrographs. Run only for online extraction."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time
import hashlib
import pandas as pd

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/hidden-binary"
APO = "https://data.sdss.org/sas/dr17/apogee/spectro/redux/dr17/visit/"
NEID = "https://neid.ipac.caltech.edu/get_file.php?filehand="
PH = "https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/"
WAVE = "WAVE_PHOENIX-ACES-AGSS-COND-2011.fits"


def ph(t, g=4.5):
    return f"lte{t:05d}-{g:.2f}-0.0.PHOENIX-ACES-AGSS-COND-2011-HiRes.fits"


def catalog():
    return pd.read_csv(HERE / "products.csv", dtype=str, keep_default_na=False)


def get(url, name, digest=""):
    import requests

    p = C / name
    C.mkdir(exist_ok=True, parents=True)
    for i in range(4):
        try:
            if not p.exists():
                with requests.get(url, stream=True, timeout=(20, 150)) as r:
                    r.raise_for_status()
                    tmp = p.with_suffix(".part")
                    with tmp.open("wb") as writer:
                        for x in r.iter_content(2**18):
                            writer.write(x)
                with tmp.open("rb") as f:
                    assert f.read(6) == b"SIMPLE" and tmp.stat().st_size % 2880 == 0
                tmp.replace(p)
            if digest:
                with p.open("rb") as f:
                    actual = hashlib.file_digest(f, "md5").hexdigest()
                if actual != digest:
                    raise ValueError((name, digest, actual))
            print(name, p.stat().st_size, flush=True)
            return p
        except (OSError, AssertionError, requests.RequestException):
            if i == 3:
                raise
            time.sleep((i + 1) * 4)


def download(group):
    q = catalog()
    if group == "models":
        jobs = [(PH + WAVE, WAVE)]
        for t, g in [
            (4800, 4.5),
            (5200, 4.5),
            (5800, 4.5),
            (4200, 4.5),
            (4500, 4.5),
            (5000, 4.5),
            (5500, 4.5),
            (6200, 3.5),
            (6200, 4),
            (3900, 4.5),
            (3300, 5.0),
            (4700, 4.5),
        ]:
            name = ph(t, g)
            jobs.append((PH + "PHOENIX-ACES-AGSS-COND-2011/Z-0.0/" + name, name))
    else:
        jobs = []
        for r in q[q.group == group].itertuples():
            if r.instrument == "APOGEE":
                url = APO + r.path
            else:
                url = NEID + r.path + "&json"
            jobs.append((url, r.path.split("/")[-1], r.archive_md5))
    assert jobs, group
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda row: get(*row), jobs))


if __name__ == "__main__":
    import sys

    for group in sys.argv[1:]:
        download(group)
