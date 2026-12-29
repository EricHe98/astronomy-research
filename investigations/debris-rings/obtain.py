"""Retrieve only the indicated TESS seasons. The archive is optional for replay."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from zipfile import ZipFile
import numpy as np

HERE = Path(__file__).resolve().parent
CACHE = HERE.parents[1] / "data" / "cache" / "debris-rings"
TARGET = 93031595
POS = (52.13965, -12.32924)
STEMS = {
    31: ("2020294194027", "0198"),
    108: ("2026250081459", "0310"),
    109: ("2026277215959", "0311"),
}


def get(name, url, params=None):
    import requests, time

    p = CACHE / name
    p.parent.mkdir(parents=True, exist_ok=True)
    if not p.exists():
        for attempt in range(4):
            try:
                r = requests.get(url, params=params, timeout=105)
                r.raise_for_status()
                pref = {".zip": b"PK", ".fits": b"SIMPLE", ".csv": b"#"}[p.suffix]
                if not r.content.startswith(pref):
                    raise ValueError((name, r.content[:70]))
                p.write_bytes(r.content)
                break
            except (requests.RequestException, ValueError):
                if attempt == 3:
                    raise
                time.sleep(2**attempt)
    return p


def roster(sec):
    t = np.loadtxt(
        get(
            f"list{sec}.csv",
            f"https://tess.mit.edu/public/target_lists/2m/all_targets_S{sec:03d}_v1.csv",
        ),
        skiprows=6,
        delimiter=",",
    )
    a, b = t[t[:, 0] == TARGET][0, 1:3]
    assert (a, b) == ((1, 1) if sec == 109 else (2, 3))
    g = t[
        (t[:, 1] == a)
        & (t[:, 2] == b)
        & (abs(t[:, 3] - 16.49) < 1)
        & (t[:, 0] != TARGET)
    ]
    metric = abs(g[:, 3] - 16.49) + 0.12 * np.hypot(
        0.977 * (g[:, 4] - 52.14), g[:, 5] + 12.33
    )
    return list(g[np.argsort(metric)[:20], 0].astype(int))


def spoc(sec, tic=TARGET, product="lc"):
    a, b = STEMS[sec]
    ident = f"{tic:016d}"
    path = "/".join(ident[j : j + 4] for j in range(0, 16, 4))
    suffix = f"tess{a}-s{sec:04d}-{ident}-{b}-s_{product}.fits"
    name = f"s{sec}" + ("" if tic == TARGET else f"_{tic}") + product + ".fits"
    if product == "fast":
        suffix = suffix.replace("-s_fast.fits", "-a_fast-lc.fits")
    p = get(
        name, f"https://archive.stsci.edu/missions/tess/tid/s{sec:04d}/{path}/{suffix}"
    )
    from astropy.io import fits

    with fits.open(p) as h:
        assert h[0].header["TICID"] == tic and h[0].header["SECTOR"] == sec
        assert (
            abs(h[1].header["TIMEDEL"] * 86400 - (20 if product == "fast" else 120))
            < 0.005
        )
    return p


def early():
    url = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"
    p = get(
        "s04.zip", url, dict(ra=POS[0], dec=POS[1], x=21, y=21, units="px", sector=4)
    )
    with ZipFile(p) as z:
        assert len(z.namelist()) == 1
        data = z.read(z.namelist()[0])
    assert data.startswith(b"SIMPLE")
    (CACHE / "s04tp.fits").write_bytes(data)


def acquire(sec, controls=True):
    if sec == 4:
        return early()
    for product in ("lc", "tp"):
        spoc(sec, product=product)
    if sec in (108, 109):
        spoc(sec, product="fast")
    if controls:

        def fetch(tic):
            try:
                spoc(sec, tic)
            except Exception as e:
                print(tic, str(e)[:160], flush=True)
                return tic

        with ThreadPoolExecutor(4) as pool:
            failed = [i for i in pool.map(fetch, roster(sec)) if i]
        if failed:
            raise RuntimeError(failed)


if __name__ == "__main__":
    import sys

    for sec in sys.argv[1:]:
        acquire(int(sec))
